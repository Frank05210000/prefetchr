// prefetchr GPU backend (Apple Metal).
//
// Zero-copy pipeline: I/O threads pread float32 file blocks straight into
// shared MTLBuffers (unified memory, no double conversion, no copy). While the
// GPU works on chunk k, the SSD is already reading chunk k+1..k+depth-1.
// The whole file is streamed inside native code; R gets the final vectors.
//
//   pf_gpu_ols   : fused beta -> M, OLS coefficients, residual sigma, Amean
//   pf_gpu_perm  : centred M, two MPS GEMMs (sums and sums of squares for all
//                  permutations), Welch t per permutation, exceedance count

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <MetalPerformanceShaders/MetalPerformanceShaders.h>

#include <atomic>
#include <cerrno>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include <fcntl.h>
#include <unistd.h>

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

namespace {

const char* kShader = R"MSL(
#include <metal_stdlib>
using namespace metal;

struct Params {
  uint nr; uint n; uint br; uint p; uint row0; uint N; uint transform;
  float clampv; uint ld; uint B1; uint ldS; uint n1; uint n2; float tol;
  uint q; float sx; float df;
  uint dt; float lo; float sc;
};

inline float tf(float x, constant Params& P) {
  if (!isfinite(x)) return NAN;            // clamp() would turn NaN into a number
  if (P.transform == 1) { x = clamp(x, P.clampv, 1.0f - P.clampv); return log2(x / (1.0f - x)); }
  return x;
}
// chunk = consecutive file blocks, each column-major (nb x n)
inline float ld_raw(device const uchar* raw, uint r, uint j, constant Params& P) {
  uint b = r / P.br; uint i = r - b * P.br; uint nb = min(P.br, P.nr - b * P.br);
  ulong k = (ulong)b * P.br * P.n + i + (ulong)j * nb;
  if (P.dt == 3) {                          // uint16 fixed point, 65535 = NA
    ushort u = ((device const ushort*)raw)[k];
    return u == 65535 ? NAN : P.lo + float(u) * P.sc;
  }
  return ((device const float*)raw)[k];
}
inline void kadd(thread float& s, thread float& c, float x) {
  float y = x - c; float t = s + y; c = (t - s) - y; s = t;
}

kernel void ols(device const uchar* raw [[buffer(0)]], constant Params& P [[buffer(1)]],
                device const float* Q [[buffer(2)]], device const float* H [[buffer(3)]],
                device float* coef [[buffer(4)]], device float* sigma [[buffer(5)]],
                device float* amean [[buffer(6)]], device uchar* flag [[buffer(7)]],
                uint r [[thread_position_in_grid]]) {
  if (r >= P.nr) return;
  uint g = P.row0 + r;
  float c[16], cc[16], q[16], qc[16];
  for (uint k = 0; k < 16; ++k) { c[k] = 0; cc[k] = 0; q[k] = 0; qc[k] = 0; }
  float s = 0, sc = 0;
  for (uint j = 0; j < P.n; ++j) {
    float v = tf(ld_raw(raw, r, j, P), P);
    if (!isfinite(v)) {
      flag[g] = 1; sigma[g] = NAN; amean[g] = NAN;
      for (uint k = 0; k < P.p; ++k) coef[k * P.N + g] = NAN;
      return;
    }
    kadd(s, sc, v);
    for (uint k = 0; k < P.p; ++k) { kadd(c[k], cc[k], v * H[j + k * P.n]); kadd(q[k], qc[k], v * Q[j + k * P.n]); }
  }
  float rss = 0, rc = 0;
  for (uint j = 0; j < P.n; ++j) {
    float v = tf(ld_raw(raw, r, j, P), P);
    float fit = 0;
    for (uint k = 0; k < P.p; ++k) fit += q[k] * Q[j + k * P.n];
    float d = v - fit;
    kadd(rss, rc, d * d);
  }
  for (uint k = 0; k < P.p; ++k) coef[k * P.N + g] = c[k];
  sigma[g] = sqrt(rss / float(P.n - P.p));
  amean[g] = s / float(P.n);
  flag[g] = 0;
}

// Centred values (and squares) into an (n x ld) row-major buffer = column-major chunk.
kernel void perm_prep(device const uchar* raw [[buffer(0)]], constant Params& P [[buffer(1)]],
                      device float* Mc [[buffer(2)]], device float* M2c [[buffer(3)]],
                      device float* tot2 [[buffer(4)]], device uchar* flag [[buffer(5)]],
                      uint r [[thread_position_in_grid]]) {
  if (r >= P.nr) return;
  uint g = P.row0 + r;
  float s = 0, sc = 0;
  bool bad = false;
  for (uint j = 0; j < P.n; ++j) {
    float v = tf(ld_raw(raw, r, j, P), P);
    if (!isfinite(v)) { bad = true; break; }
    kadd(s, sc, v);
  }
  if (bad) {
    flag[g] = 1; tot2[r] = 0;
    for (uint j = 0; j < P.n; ++j) { Mc[r + (ulong)j * P.ld] = 0; M2c[r + (ulong)j * P.ld] = 0; }
    return;
  }
  float mean = s / float(P.n), t2 = 0, tc = 0;
  for (uint j = 0; j < P.n; ++j) {
    float d = tf(ld_raw(raw, r, j, P), P) - mean;
    Mc[r + (ulong)j * P.ld] = d; M2c[r + (ulong)j * P.ld] = d * d;
    kadd(t2, tc, d * d);
  }
  tot2[r] = t2; flag[g] = 0;
}

inline float welch(float s2, float q2, float T2, constant Params& P) {
  float n1 = float(P.n1), n2 = float(P.n2);
  float s1 = -s2, q1 = T2 - q2;           // rows are centred: total sum = 0
  float v1 = (q1 - s1 * s1 / n1) / (n1 - 1.0f), v2 = (q2 - s2 * s2 / n2) / (n2 - 1.0f);
  return (s2 / n2 - s1 / n1) / sqrt(v1 / n1 + v2 / n2);
}

kernel void perm_count(device const float* S1 [[buffer(0)]], device const float* S2 [[buffer(1)]],
                       device const float* tot2 [[buffer(2)]], constant Params& P [[buffer(3)]],
                       device float* tobs [[buffer(4)]], device uint* cnt [[buffer(5)]],
                       device const uchar* flag [[buffer(6)]], uint r [[thread_position_in_grid]]) {
  if (r >= P.nr) return;
  uint g = P.row0 + r;
  if (flag[g]) { tobs[g] = NAN; cnt[g] = 0; return; }
  float T2 = tot2[r];
  ulong base = (ulong)r * P.ldS;
  float t0 = welch(S1[base], S2[base], T2, P);
  float thr = fabs(t0) * (1.0f - P.tol);
  uint c = 0;
  for (uint b = 1; b < P.B1; ++b) c += fabs(welch(S1[base + b], S2[base + b], T2, P)) >= thr ? 1u : 0u;
  tobs[g] = t0; cnt[g] = c;
}

// Freedman-Lane: G = centred rows x [R_Z P_b' xt | R_Z P_b' q_1..q | q_1..q], laid out
// per permutation b as (q + 1) columns, then q columns for the observed covariate fit.
inline float fl_t(device const float* G, ulong base, uint b, float T, constant Params& P) {
  uint q1 = P.q + 1;
  float a = G[base + (ulong)b * q1], c = 0;
  for (uint k = 1; k < q1; ++k) { float v = G[base + (ulong)b * q1 + k]; c += v * v; }
  float rss = max(T - c - a * a / P.sx, 1e-30f);
  return (a / P.sx) / sqrt(rss / (P.df * P.sx));
}
kernel void fl_count(device const float* G [[buffer(0)]], device const float* tot2 [[buffer(1)]],
                     constant Params& P [[buffer(2)]], device float* tobs [[buffer(3)]],
                     device uint* cnt [[buffer(4)]], device const uchar* flag [[buffer(5)]],
                     uint r [[thread_position_in_grid]]) {
  if (r >= P.nr) return;
  uint g = P.row0 + r;
  if (flag[g]) { tobs[g] = NAN; cnt[g] = 0; return; }
  ulong base = (ulong)r * P.ldS;
  float T = tot2[r];
  ulong toff = base + (ulong)P.B1 * (P.q + 1);
  for (uint k = 0; k < P.q; ++k) { float v = G[toff + k]; T -= v * v; }
  float t0 = fl_t(G, base, 0, T, P);
  float thr = fabs(t0) * (1.0f - P.tol);
  uint c = 0;
  for (uint b = 1; b < P.B1; ++b) c += fabs(fl_t(G, base, b, T, P)) >= thr ? 1u : 0u;
  tobs[g] = t0; cnt[g] = c;
}
)MSL";

struct Params {
  uint32_t nr, n, br, p, row0, N, transform;
  float clampv;
  uint32_t ld, B1, ldS, n1, n2;
  float tol;
  uint32_t q;
  float sx, df;
  uint32_t dt;
  float lo, sc;
};

struct Ctx {
  id<MTLDevice> dev = nil;
  id<MTLCommandQueue> queue = nil;
  id<MTLComputePipelineState> ols = nil, prep = nil, count = nil, flc = nil;
  std::string err;
};
Ctx g;

bool ensure_ctx(std::string& err) {
  if (g.ols != nil) return true;
  @autoreleasepool {
    g.dev = MTLCreateSystemDefaultDevice();
    if (g.dev == nil) { err = "no Metal GPU on this machine"; return false; }
    g.queue = [g.dev newCommandQueue];
    MTLCompileOptions* opt = [[MTLCompileOptions alloc] init];
    if (@available(macOS 15.0, *)) opt.mathMode = MTLMathModeSafe;   // keep Kahan summation
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
    else opt.fastMathEnabled = NO;
#pragma clang diagnostic pop
    NSError* e = nil;
    id<MTLLibrary> lib = [g.dev newLibraryWithSource:[NSString stringWithUTF8String:kShader] options:opt error:&e];
    if (lib == nil) { err = std::string("shader compile failed: ") + [[e localizedDescription] UTF8String]; return false; }
    auto mk = [&](const char* name) -> id<MTLComputePipelineState> {
      NSError* e2 = nil;
      id<MTLFunction> f = [lib newFunctionWithName:[NSString stringWithUTF8String:name]];
      return f ? [g.dev newComputePipelineStateWithFunction:f error:&e2] : nil;
    };
    g.ols = mk("ols"); g.prep = mk("perm_prep"); g.count = mk("perm_count"); g.flc = mk("fl_count");
    if (!g.ols || !g.prep || !g.count || !g.flc) { err = "pipeline creation failed"; g.ols = nil; return false; }
  }
  return true;
}

// ----- file header (same format as prefetchr.cpp) -----
struct Header { int64_t nrow = 0, ncol = 0, block_rows = 0; int32_t dtype = 0; int64_t data_offset = 4096; double lo = 0, scale = 1; };
inline int64_t esz(const Header& h) { return h.dtype == 3 ? 2 : 4; }

bool read_full(int fd, void* buf, size_t n, off_t off) {
  char* p = static_cast<char*>(buf);
  while (n > 0) {
    size_t want = n < ((size_t)1 << 30) ? n : ((size_t)1 << 30);
    ssize_t r = pread(fd, p, want, off);
    if (r < 0 && errno == EINTR) continue;
    if (r <= 0) return false;
    p += r; n -= (size_t)r; off += r;
  }
  return true;
}

bool read_header(int fd, Header& h) {
  char b[64];
  if (!read_full(fd, b, sizeof b, 0) || std::memcmp(b, "PFMAT01", 8) != 0) return false;
  std::memcpy(&h.nrow, b + 8, 8); std::memcpy(&h.ncol, b + 16, 8); std::memcpy(&h.block_rows, b + 24, 8);
  std::memcpy(&h.dtype, b + 32, 4); std::memcpy(&h.data_offset, b + 40, 8);
  std::memcpy(&h.lo, b + 48, 8); std::memcpy(&h.scale, b + 56, 8);
  return true;
}

// ----- zero-copy prefetch ring of shared MTLBuffers -----
struct Ring {
  int fd = -1;
  Header h;
  int64_t chunk_rows = 0, nchunks = 0;
  int depth = 3;
  std::vector<id<MTLBuffer>> bufs;
  std::vector<int64_t> ready, freed;  // per slot: position loaded / last position released
  std::mutex mu;
  std::condition_variable cv;
  std::atomic<int64_t> next{0}, bytes{0}, io_ns{0}, gpu_ns{0};
  bool stop = false;
  int64_t completed = 0;  // GPU command buffers finished (guarded by mu)
  std::string error;
  std::vector<std::thread> threads;

  void reader() {
    for (;;) {
      int64_t p = next.fetch_add(1);
      if (p >= nchunks) return;
      int s = (int)(p % depth);
      {
        std::unique_lock<std::mutex> lk(mu);
        cv.wait(lk, [&] { return stop || p < depth || freed[s] == p - depth; });
        if (stop) return;
      }
      int64_t row0 = p * chunk_rows, nr = std::min(chunk_rows, h.nrow - row0);
      auto t0 = std::chrono::steady_clock::now();
      const int64_t es = esz(h);
      bool ok = read_full(fd, [bufs[s] contents], (size_t)(nr * h.ncol * es), (off_t)(h.data_offset + row0 * h.ncol * es));
      io_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0).count();
      bytes += nr * h.ncol * es;
      {
        std::lock_guard<std::mutex> lk(mu);
        if (!ok && error.empty()) error = std::string("read failed: ") + std::strerror(errno);
        ready[s] = p;
      }
      cv.notify_all();
    }
  }
  ~Ring() {
    { std::lock_guard<std::mutex> lk(mu); stop = true; }
    cv.notify_all();
    for (auto& t : threads) if (t.joinable()) t.join();
    if (fd >= 0) close(fd);
  }
};

void chk_interrupt(void*) { R_CheckUserInterrupt(); }
bool interrupted() { return !R_ToplevelExec(chk_interrupt, nullptr); }

// Streams the file; encode(cb, slot_buffer, row0, nr) adds the GPU work for one chunk.
template <class Encode>
bool run_ring(const char* path, int64_t chunk_rows, int depth, bool nocache, Header& hout,
              double stats[4], std::string& err, Encode encode) {
  Ring R;
  R.fd = open(path, O_RDONLY);
  if (R.fd < 0) { err = std::string("cannot open ") + path; return false; }
  if (!read_header(R.fd, R.h)) { err = "not a prefetchr file"; return false; }
  if (R.h.dtype != 2 && R.h.dtype != 3) { err = "GPU backend needs a float32 or uint16 file (pfm_write(..., dtype = \"float32\"))"; return false; }
  if (nocache) fcntl(R.fd, F_NOCACHE, 1);
  hout = R.h;
  int64_t br = R.h.block_rows;
  R.chunk_rows = std::max<int64_t>(br, chunk_rows / br * br);
  R.nchunks = (R.h.nrow + R.chunk_rows - 1) / R.chunk_rows;
  R.depth = std::max(2, depth);
  R.ready.assign(R.depth, -1);
  R.freed.assign(R.depth, -1);
  size_t slot_bytes = (size_t)(std::min(R.chunk_rows, R.h.nrow) * R.h.ncol * esz(R.h));
  for (int i = 0; i < R.depth; ++i) {
    id<MTLBuffer> b = [g.dev newBufferWithLength:slot_bytes options:MTLResourceStorageModeShared];
    if (b == nil) { err = "cannot allocate GPU buffer"; return false; }
    R.bufs.push_back(b);
  }
  R.threads.emplace_back(&Ring::reader, &R);
  if (R.depth > 2) R.threads.emplace_back(&Ring::reader, &R);
  auto t_start = std::chrono::steady_clock::now();
  double wait_s = 0;
  id<MTLCommandBuffer> last = nil;
  Ring* Rp = &R;
  int64_t committed = 0;
  for (int64_t p = 0; p < R.nchunks; ++p) {
    int s = (int)(p % R.depth);
    auto w0 = std::chrono::steady_clock::now();
    for (;;) {
      std::unique_lock<std::mutex> lk(R.mu);
      if (R.cv.wait_for(lk, std::chrono::milliseconds(100), [&] { return R.ready[s] == p || !R.error.empty(); })) break;
      lk.unlock();
      if (interrupted()) { std::lock_guard<std::mutex> l2(R.mu); R.error = "interrupted"; }
    }
    wait_s += std::chrono::duration<double>(std::chrono::steady_clock::now() - w0).count();
    if (!R.error.empty()) break;
    int64_t row0 = p * R.chunk_rows, nr = std::min(R.chunk_rows, R.h.nrow - row0);
    @autoreleasepool {
      id<MTLCommandBuffer> cb = [g.queue commandBuffer];
      encode(cb, R.bufs[s], row0, nr, R.chunk_rows);
      [cb addCompletedHandler:^(id<MTLCommandBuffer> done) {
        Rp->gpu_ns += (int64_t)((done.GPUEndTime - done.GPUStartTime) * 1e9);
        {
          std::lock_guard<std::mutex> lk(Rp->mu);
          if (done.status == MTLCommandBufferStatusError && Rp->error.empty()) Rp->error = "GPU command failed";
          Rp->freed[s] = p;
          Rp->completed++;
        }
        Rp->cv.notify_all();
      }];
      [cb commit];
      last = cb;
      committed++;
    }
  }
  if (last != nil) [last waitUntilCompleted];
  {  // completion handlers may still be running: wait for all of them
    std::unique_lock<std::mutex> lk(R.mu);
    R.cv.wait(lk, [&] { return R.completed >= committed; });
  }
  stats[0] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
  stats[1] = R.io_ns.load() / 1e9;
  stats[2] = R.gpu_ns.load() / 1e9;
  stats[3] = wait_s;
  if (!R.error.empty()) { err = R.error; return false; }
  return true;
}

void dispatch(id<MTLComputeCommandEncoder> enc, id<MTLComputePipelineState> ps, int64_t n) {
  NSUInteger tg = std::min<NSUInteger>(ps.maxTotalThreadsPerThreadgroup, 256);
  [enc setComputePipelineState:ps];
  [enc dispatchThreads:MTLSizeMake((NSUInteger)n, 1, 1) threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];
}

id<MTLBuffer> fbuf(const double* x, size_t n) {
  id<MTLBuffer> b = [g.dev newBufferWithLength:std::max<size_t>(n, 1) * 4 options:MTLResourceStorageModeShared];
  float* f = (float*)[b contents];
  for (size_t i = 0; i < n; ++i) f[i] = (float)x[i];
  return b;
}

SEXP stats_vec(const double st[4]) {
  SEXP v = PROTECT(Rf_allocVector(REALSXP, 4));
  for (int i = 0; i < 4; ++i) REAL(v)[i] = st[i];
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, 4));
  const char* n[] = {"wall_seconds", "io_seconds", "gpu_seconds", "wait_seconds"};
  for (int i = 0; i < 4; ++i) SET_STRING_ELT(nm, i, Rf_mkChar(n[i]));
  Rf_setAttrib(v, R_NamesSymbol, nm);
  UNPROTECT(2);
  return v;
}

}  // namespace

extern "C" {

SEXP pf_gpu_info() {
  std::string err;
  bool ok = ensure_ctx(err);
  const char* nm[] = {"available", "name", "max_buffer_GB", "recommended_working_set_GB", "unified_memory", "message", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, nm));
  SET_VECTOR_ELT(out, 0, Rf_ScalarLogical(ok));
  SET_VECTOR_ELT(out, 1, Rf_mkString(ok ? [[g.dev name] UTF8String] : ""));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(ok ? g.dev.maxBufferLength / 1e9 : NA_REAL));
  SET_VECTOR_ELT(out, 3, Rf_ScalarReal(ok ? g.dev.recommendedMaxWorkingSetSize / 1e9 : NA_REAL));
  SET_VECTOR_ELT(out, 4, Rf_ScalarLogical(ok ? g.dev.hasUnifiedMemory : NA_LOGICAL));
  SET_VECTOR_ELT(out, 5, Rf_mkString(err.c_str()));
  UNPROTECT(1);
  return out;
}

// Q, H: n x p (column-major, double); returns list(coef N x p, sigma, amean, flag, stats)
SEXP pf_gpu_ols(SEXP path, SEXP Q_, SEXP H_, SEXP chunk_rows_, SEXP depth_, SEXP nocache_,
                SEXP transform_, SEXP clamp_) {
  std::string err;
  if (!ensure_ctx(err)) Rf_error("%s", err.c_str());
  const int n = Rf_nrows(Q_), p = Rf_ncols(Q_);
  if (p > 16) Rf_error("GPU OLS supports at most 16 coefficients");
  int fd = open(CHAR(STRING_ELT(path, 0)), O_RDONLY);
  Header h;
  bool hok = fd >= 0 && read_header(fd, h);
  if (fd >= 0) close(fd);
  if (!hok) Rf_error("cannot read file header");
  if (h.ncol != n) Rf_error("design has %d rows but the file has %lld columns", n, (long long)h.ncol);
  const int64_t N = h.nrow;
  id<MTLBuffer> Qb = fbuf(REAL(Q_), (size_t)n * p), Hb = fbuf(REAL(H_), (size_t)n * p);
  id<MTLBuffer> coef = [g.dev newBufferWithLength:(size_t)std::max<int64_t>(N, 1) * p * 4 options:MTLResourceStorageModeShared];
  id<MTLBuffer> sig = [g.dev newBufferWithLength:(size_t)std::max<int64_t>(N, 1) * 4 options:MTLResourceStorageModeShared];
  id<MTLBuffer> am = [g.dev newBufferWithLength:(size_t)std::max<int64_t>(N, 1) * 4 options:MTLResourceStorageModeShared];
  id<MTLBuffer> fl = [g.dev newBufferWithLength:(size_t)std::max<int64_t>(N, 1) options:MTLResourceStorageModeShared];
  const int transform = Rf_asInteger(transform_);
  const float clampv = (float)Rf_asReal(clamp_);
  double st[4];
  Header hh;
  bool ok = run_ring(CHAR(STRING_ELT(path, 0)), (int64_t)Rf_asReal(chunk_rows_), Rf_asInteger(depth_),
                     Rf_asLogical(nocache_) == TRUE, hh, st, err,
                     [&](id<MTLCommandBuffer> cb, id<MTLBuffer> raw, int64_t row0, int64_t nr, int64_t) {
    Params P{(uint32_t)nr, (uint32_t)n, (uint32_t)hh.block_rows, (uint32_t)p, (uint32_t)row0, (uint32_t)N,
             (uint32_t)transform, clampv, 0, 0, 0, 0, 0, 0.f, 0, 0.f, 0.f, (uint32_t)hh.dtype, (float)hh.lo, (float)hh.scale};
    id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
    [enc setBuffer:raw offset:0 atIndex:0];
    [enc setBytes:&P length:sizeof P atIndex:1];
    [enc setBuffer:Qb offset:0 atIndex:2]; [enc setBuffer:Hb offset:0 atIndex:3];
    [enc setBuffer:coef offset:0 atIndex:4]; [enc setBuffer:sig offset:0 atIndex:5];
    [enc setBuffer:am offset:0 atIndex:6]; [enc setBuffer:fl offset:0 atIndex:7];
    dispatch(enc, g.ols, nr);
    [enc endEncoding];
  });
  if (!ok) Rf_error("%s", err.c_str());
  const char* nm[] = {"coefficients", "sigma", "Amean", "flag", "stats", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, nm));
  SEXP C = PROTECT(Rf_allocMatrix(REALSXP, (int)N, p));
  const float* cf = (const float*)[coef contents];
  for (int64_t i = 0; i < N * p; ++i) REAL(C)[i] = cf[i];
  SEXP S = PROTECT(Rf_allocVector(REALSXP, N)), A = PROTECT(Rf_allocVector(REALSXP, N)), F = PROTECT(Rf_allocVector(LGLSXP, N));
  const float* sf = (const float*)[sig contents]; const float* af = (const float*)[am contents];
  const uint8_t* ff = (const uint8_t*)[fl contents];
  for (int64_t i = 0; i < N; ++i) { REAL(S)[i] = sf[i]; REAL(A)[i] = af[i]; LOGICAL(F)[i] = ff[i] != 0; }
  SET_VECTOR_ELT(out, 0, C); SET_VECTOR_ELT(out, 1, S); SET_VECTOR_ELT(out, 2, A); SET_VECTOR_ELT(out, 3, F);
  SET_VECTOR_ELT(out, 4, stats_vec(st));
  UNPROTECT(5);
  return out;
}

// Pm: n x B1 (column-major double, 0/1; column 1 = observed labels). Group 2 = 1.
SEXP pf_gpu_perm(SEXP path, SEXP Pm_, SEXP chunk_rows_, SEXP depth_, SEXP nocache_,
                 SEXP transform_, SEXP clamp_, SEXP tol_) {
  std::string err;
  if (!ensure_ctx(err)) Rf_error("%s", err.c_str());
  const int n = Rf_nrows(Pm_), B1 = Rf_ncols(Pm_);
  int fd = open(CHAR(STRING_ELT(path, 0)), O_RDONLY);
  Header h;
  bool hok = fd >= 0 && read_header(fd, h);
  if (fd >= 0) close(fd);
  if (!hok) Rf_error("cannot read file header");
  if (h.ncol != n) Rf_error("permutation matrix has %d rows but the file has %lld columns", n, (long long)h.ncol);
  const int64_t N = h.nrow;
  const double* Pm = REAL(Pm_);
  int n2 = 0;
  for (int i = 0; i < n; ++i) n2 += Pm[i] != 0;
  const uint32_t ldS = (uint32_t)((B1 + 3) / 4 * 4);
  // permutation matrix, row-major n x ldS (float)
  id<MTLBuffer> Pb = [g.dev newBufferWithLength:(size_t)n * ldS * 4 options:MTLResourceStorageModeShared];
  float* pf = (float*)[Pb contents];
  std::memset(pf, 0, (size_t)n * ldS * 4);
  for (int j = 0; j < B1; ++j) for (int i = 0; i < n; ++i) pf[(size_t)i * ldS + j] = (float)Pm[i + (size_t)j * n];
  int64_t br = h.block_rows;
  int64_t cr = std::max<int64_t>(br, (int64_t)Rf_asReal(chunk_rows_) / br * br);
  cr = std::min(cr, std::max<int64_t>(br, (N + br - 1) / br * br));
  const uint32_t ld = (uint32_t)((cr + 15) / 16 * 16);
  id<MTLBuffer> Mc = [g.dev newBufferWithLength:(size_t)n * ld * 4 options:MTLResourceStorageModePrivate];
  id<MTLBuffer> M2c = [g.dev newBufferWithLength:(size_t)n * ld * 4 options:MTLResourceStorageModePrivate];
  id<MTLBuffer> S1 = [g.dev newBufferWithLength:(size_t)ld * ldS * 4 options:MTLResourceStorageModePrivate];
  id<MTLBuffer> S2 = [g.dev newBufferWithLength:(size_t)ld * ldS * 4 options:MTLResourceStorageModePrivate];
  id<MTLBuffer> tot2 = [g.dev newBufferWithLength:(size_t)ld * 4 options:MTLResourceStorageModePrivate];
  id<MTLBuffer> tobs = [g.dev newBufferWithLength:(size_t)std::max<int64_t>(N, 1) * 4 options:MTLResourceStorageModeShared];
  id<MTLBuffer> cnt = [g.dev newBufferWithLength:(size_t)std::max<int64_t>(N, 1) * 4 options:MTLResourceStorageModeShared];
  id<MTLBuffer> fl = [g.dev newBufferWithLength:(size_t)std::max<int64_t>(N, 1) options:MTLResourceStorageModeShared];
  if (!Mc || !M2c || !S1 || !S2) Rf_error("cannot allocate GPU scratch buffers; use a smaller chunk_rows");
  MPSMatrixDescriptor* dA = [MPSMatrixDescriptor matrixDescriptorWithRows:n columns:ld rowBytes:ld * 4 dataType:MPSDataTypeFloat32];
  MPSMatrixDescriptor* dB = [MPSMatrixDescriptor matrixDescriptorWithRows:n columns:B1 rowBytes:ldS * 4 dataType:MPSDataTypeFloat32];
  MPSMatrix* A1 = [[MPSMatrix alloc] initWithBuffer:Mc descriptor:dA];
  MPSMatrix* A2 = [[MPSMatrix alloc] initWithBuffer:M2c descriptor:dA];
  MPSMatrix* Bm = [[MPSMatrix alloc] initWithBuffer:Pb descriptor:dB];
  MPSMatrixMultiplication* mmFull = nil;
  MPSMatrixMultiplication* mmLast = nil;
  int64_t lastNr = -1;
  const int transform = Rf_asInteger(transform_);
  const float clampv = (float)Rf_asReal(clamp_), tol = (float)Rf_asReal(tol_);
  double st[4];
  Header hh;
  bool ok = run_ring(CHAR(STRING_ELT(path, 0)), cr, Rf_asInteger(depth_), Rf_asLogical(nocache_) == TRUE, hh, st, err,
                     [&](id<MTLCommandBuffer> cb, id<MTLBuffer> raw, int64_t row0, int64_t nr, int64_t chunk) {
    Params P{(uint32_t)nr, (uint32_t)n, (uint32_t)hh.block_rows, 0, (uint32_t)row0, (uint32_t)N,
             (uint32_t)transform, clampv, ld, (uint32_t)B1, ldS, (uint32_t)(n - n2), (uint32_t)n2, tol, 0, 0.f, 0.f, (uint32_t)hh.dtype, (float)hh.lo, (float)hh.scale};
    id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
    [enc setBuffer:raw offset:0 atIndex:0]; [enc setBytes:&P length:sizeof P atIndex:1];
    [enc setBuffer:Mc offset:0 atIndex:2]; [enc setBuffer:M2c offset:0 atIndex:3];
    [enc setBuffer:tot2 offset:0 atIndex:4]; [enc setBuffer:fl offset:0 atIndex:5];
    dispatch(enc, g.prep, nr);
    [enc endEncoding];
    MPSMatrixMultiplication* mm;
    if (nr == chunk) {
      if (!mmFull) mmFull = [[MPSMatrixMultiplication alloc] initWithDevice:g.dev transposeLeft:YES transposeRight:NO
                              resultRows:nr resultColumns:B1 interiorColumns:n alpha:1.0 beta:0.0];
      mm = mmFull;
    } else {
      if (!mmLast || lastNr != nr) { mmLast = [[MPSMatrixMultiplication alloc] initWithDevice:g.dev transposeLeft:YES transposeRight:NO
                              resultRows:nr resultColumns:B1 interiorColumns:n alpha:1.0 beta:0.0]; lastNr = nr; }
      mm = mmLast;
    }
    MPSMatrixDescriptor* dC = [MPSMatrixDescriptor matrixDescriptorWithRows:nr columns:B1 rowBytes:ldS * 4 dataType:MPSDataTypeFloat32];
    MPSMatrix* C1 = [[MPSMatrix alloc] initWithBuffer:S1 descriptor:dC];
    MPSMatrix* C2 = [[MPSMatrix alloc] initWithBuffer:S2 descriptor:dC];
    [mm encodeToCommandBuffer:cb leftMatrix:A1 rightMatrix:Bm resultMatrix:C1];
    [mm encodeToCommandBuffer:cb leftMatrix:A2 rightMatrix:Bm resultMatrix:C2];
    id<MTLComputeCommandEncoder> e2 = [cb computeCommandEncoder];
    [e2 setBuffer:S1 offset:0 atIndex:0]; [e2 setBuffer:S2 offset:0 atIndex:1];
    [e2 setBuffer:tot2 offset:0 atIndex:2]; [e2 setBytes:&P length:sizeof P atIndex:3];
    [e2 setBuffer:tobs offset:0 atIndex:4]; [e2 setBuffer:cnt offset:0 atIndex:5];
    [e2 setBuffer:fl offset:0 atIndex:6];
    dispatch(e2, g.count, nr);
    [e2 endEncoding];
  });
  if (!ok) Rf_error("%s", err.c_str());
  const char* nm[] = {"t", "count", "flag", "stats", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, nm));
  SEXP T = PROTECT(Rf_allocVector(REALSXP, N)), Cn = PROTECT(Rf_allocVector(REALSXP, N)), F = PROTECT(Rf_allocVector(LGLSXP, N));
  const float* tf = (const float*)[tobs contents]; const uint32_t* cf = (const uint32_t*)[cnt contents];
  const uint8_t* ff = (const uint8_t*)[fl contents];
  for (int64_t i = 0; i < N; ++i) { REAL(T)[i] = tf[i]; REAL(Cn)[i] = cf[i]; LOGICAL(F)[i] = ff[i] != 0; }
  SET_VECTOR_ELT(out, 0, T); SET_VECTOR_ELT(out, 1, Cn); SET_VECTOR_ELT(out, 2, F);
  SET_VECTOR_ELT(out, 3, stats_vec(st));
  UNPROTECT(4);
  return out;
}

// Freedman-Lane permutation test of one coefficient with covariates.
// A: n x NC (column-major double), NC = B1 * (q + 1) + q. Returns list(t, count, flag, stats).
SEXP pf_gpu_flperm(SEXP path, SEXP A_, SEXP B1_, SEXP q_, SEXP sx_, SEXP df_, SEXP chunk_rows_, SEXP depth_,
                   SEXP nocache_, SEXP transform_, SEXP clamp_, SEXP tol_) {
  std::string err;
  if (!ensure_ctx(err)) Rf_error("%s", err.c_str());
  const int n = Rf_nrows(A_), NC = Rf_ncols(A_), B1 = Rf_asInteger(B1_), q = Rf_asInteger(q_);
  if (NC != B1 * (q + 1) + q) Rf_error("bad column count of the projection matrix");
  int fd = open(CHAR(STRING_ELT(path, 0)), O_RDONLY);
  Header h;
  bool hok = fd >= 0 && read_header(fd, h);
  if (fd >= 0) close(fd);
  if (!hok) Rf_error("cannot read file header");
  if (h.ncol != n) Rf_error("design has %d rows but the file has %lld columns", n, (long long)h.ncol);
  const int64_t N = h.nrow;
  const double* A = REAL(A_);
  const uint32_t ldS = (uint32_t)((NC + 3) / 4 * 4);
  id<MTLBuffer> Ab = [g.dev newBufferWithLength:(size_t)n * ldS * 4 options:MTLResourceStorageModeShared];
  float* af = (float*)[Ab contents];
  std::memset(af, 0, (size_t)n * ldS * 4);
  for (int j = 0; j < NC; ++j) for (int i = 0; i < n; ++i) af[(size_t)i * ldS + j] = (float)A[i + (size_t)j * n];
  int64_t br = h.block_rows;
  int64_t cr = std::max<int64_t>(br, (int64_t)Rf_asReal(chunk_rows_) / br * br);
  cr = std::min(cr, std::max<int64_t>(br, (N + br - 1) / br * br));
  const uint32_t ld = (uint32_t)((cr + 15) / 16 * 16);
  id<MTLBuffer> Mc = [g.dev newBufferWithLength:(size_t)n * ld * 4 options:MTLResourceStorageModePrivate];
  id<MTLBuffer> M2c = [g.dev newBufferWithLength:(size_t)n * ld * 4 options:MTLResourceStorageModePrivate];
  id<MTLBuffer> G = [g.dev newBufferWithLength:(size_t)ld * ldS * 4 options:MTLResourceStorageModePrivate];
  id<MTLBuffer> tot2 = [g.dev newBufferWithLength:(size_t)ld * 4 options:MTLResourceStorageModePrivate];
  id<MTLBuffer> tobs = [g.dev newBufferWithLength:(size_t)std::max<int64_t>(N, 1) * 4 options:MTLResourceStorageModeShared];
  id<MTLBuffer> cnt = [g.dev newBufferWithLength:(size_t)std::max<int64_t>(N, 1) * 4 options:MTLResourceStorageModeShared];
  id<MTLBuffer> fl = [g.dev newBufferWithLength:(size_t)std::max<int64_t>(N, 1) options:MTLResourceStorageModeShared];
  if (!Mc || !M2c || !G) Rf_error("cannot allocate GPU scratch buffers; use a smaller chunk_mb");
  MPSMatrixDescriptor* dA = [MPSMatrixDescriptor matrixDescriptorWithRows:n columns:ld rowBytes:ld * 4 dataType:MPSDataTypeFloat32];
  MPSMatrixDescriptor* dB = [MPSMatrixDescriptor matrixDescriptorWithRows:n columns:NC rowBytes:ldS * 4 dataType:MPSDataTypeFloat32];
  MPSMatrix* L = [[MPSMatrix alloc] initWithBuffer:Mc descriptor:dA];
  MPSMatrix* Rm = [[MPSMatrix alloc] initWithBuffer:Ab descriptor:dB];
  MPSMatrixMultiplication* mmFull = nil;
  MPSMatrixMultiplication* mmLast = nil;
  int64_t lastNr = -1;
  const int transform = Rf_asInteger(transform_);
  const float clampv = (float)Rf_asReal(clamp_), tol = (float)Rf_asReal(tol_);
  const float sx = (float)Rf_asReal(sx_), dfv = (float)Rf_asReal(df_);
  double st[4];
  Header hh;
  bool ok = run_ring(CHAR(STRING_ELT(path, 0)), cr, Rf_asInteger(depth_), Rf_asLogical(nocache_) == TRUE, hh, st, err,
                     [&](id<MTLCommandBuffer> cb, id<MTLBuffer> raw, int64_t row0, int64_t nr, int64_t chunk) {
    Params P{(uint32_t)nr, (uint32_t)n, (uint32_t)hh.block_rows, 0, (uint32_t)row0, (uint32_t)N,
             (uint32_t)transform, clampv, ld, (uint32_t)B1, ldS, 0, 0, tol, (uint32_t)q, sx, dfv, (uint32_t)hh.dtype, (float)hh.lo, (float)hh.scale};
    id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
    [enc setBuffer:raw offset:0 atIndex:0]; [enc setBytes:&P length:sizeof P atIndex:1];
    [enc setBuffer:Mc offset:0 atIndex:2]; [enc setBuffer:M2c offset:0 atIndex:3];
    [enc setBuffer:tot2 offset:0 atIndex:4]; [enc setBuffer:fl offset:0 atIndex:5];
    dispatch(enc, g.prep, nr);
    [enc endEncoding];
    MPSMatrixMultiplication* mm;
    if (nr == chunk) {
      if (!mmFull) mmFull = [[MPSMatrixMultiplication alloc] initWithDevice:g.dev transposeLeft:YES transposeRight:NO
                              resultRows:nr resultColumns:NC interiorColumns:n alpha:1.0 beta:0.0];
      mm = mmFull;
    } else {
      if (!mmLast || lastNr != nr) { mmLast = [[MPSMatrixMultiplication alloc] initWithDevice:g.dev transposeLeft:YES transposeRight:NO
                              resultRows:nr resultColumns:NC interiorColumns:n alpha:1.0 beta:0.0]; lastNr = nr; }
      mm = mmLast;
    }
    MPSMatrixDescriptor* dC = [MPSMatrixDescriptor matrixDescriptorWithRows:nr columns:NC rowBytes:ldS * 4 dataType:MPSDataTypeFloat32];
    MPSMatrix* C = [[MPSMatrix alloc] initWithBuffer:G descriptor:dC];
    [mm encodeToCommandBuffer:cb leftMatrix:L rightMatrix:Rm resultMatrix:C];
    id<MTLComputeCommandEncoder> e2 = [cb computeCommandEncoder];
    [e2 setBuffer:G offset:0 atIndex:0]; [e2 setBuffer:tot2 offset:0 atIndex:1];
    [e2 setBytes:&P length:sizeof P atIndex:2]; [e2 setBuffer:tobs offset:0 atIndex:3];
    [e2 setBuffer:cnt offset:0 atIndex:4]; [e2 setBuffer:fl offset:0 atIndex:5];
    dispatch(e2, g.flc, nr);
    [e2 endEncoding];
  });
  if (!ok) Rf_error("%s", err.c_str());
  const char* nm[] = {"t", "count", "flag", "stats", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, nm));
  SEXP T = PROTECT(Rf_allocVector(REALSXP, N)), Cn = PROTECT(Rf_allocVector(REALSXP, N)), F = PROTECT(Rf_allocVector(LGLSXP, N));
  const float* tf = (const float*)[tobs contents]; const uint32_t* cf = (const uint32_t*)[cnt contents];
  const uint8_t* ff = (const uint8_t*)[fl contents];
  for (int64_t i = 0; i < N; ++i) { REAL(T)[i] = tf[i]; REAL(Cn)[i] = cf[i]; LOGICAL(F)[i] = ff[i] != 0; }
  SET_VECTOR_ELT(out, 0, T); SET_VECTOR_ELT(out, 1, Cn); SET_VECTOR_ELT(out, 2, F);
  SET_VECTOR_ELT(out, 3, stats_vec(st));
  UNPROTECT(4);
  return out;
}

}  // extern "C"
