// prefetchr: row-block matrix files on SSD + background prefetch reader.
//
// File layout (.pfm)
//   bytes 0..4095   header: magic "PFMAT01\0", int64 nrow, int64 ncol,
//                   int64 block_rows, int32 dtype (1 = float64, 2 = float32,
//                   3 = uint16 fixed point), int32 reserved, int64 data_offset (= 4096),
//                   double lo, double scale (uint16: value = lo + u * scale, u = 65535 is NA)
//   then row blocks in order. Block b holds rows [b*block_rows, ...), stored
//   column-major (nr x ncol). Because every block before b is full, the byte
//   offset of any row r0 that starts a block is data_offset + r0*ncol*esize,
//   so k consecutive blocks are one contiguous byte range (one pread).
//
// Stream
//   I/O threads read chunks (k file blocks) in the order of a plan into a
//   ring of `depth` slots, converting to double and to one column-major
//   chunk. The R thread takes the next ready slot (pf_stream_next), copies it
//   into an R matrix and frees the slot. No R API is called off the R thread.

#include <atomic>
#include <cerrno>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cmath>
#include <cstring>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#ifdef __APPLE__
#include <mach/mach.h>
#include <sys/sysctl.h>
#endif

#define R_NO_REMAP
#include <R.h>
#include <R_ext/Rdynload.h>
#include <Rinternals.h>

namespace {

const char MAGIC[8] = {'P', 'F', 'M', 'A', 'T', '0', '1', '\0'};
const int64_t DATA_OFFSET = 4096;
const size_t MAX_IO = (size_t)1 << 30;  // macOS read/write limit per call

struct Header {
  int64_t nrow = 0, ncol = 0, block_rows = 0;
  int32_t dtype = 2;
  int64_t data_offset = DATA_OFFSET;
  double lo = 0, scale = 1;
};

inline int64_t esize(int32_t dt) { return dt == 3 ? 2 : dt == 2 ? 4 : 8; }
const uint16_t U16_NA = 65535;

using Clock = std::chrono::steady_clock;
inline double secs(Clock::time_point a, Clock::time_point b) {
  return std::chrono::duration<double>(b - a).count();
}

bool read_full(int fd, void* buf, size_t n, off_t off) {
  char* p = static_cast<char*>(buf);
  while (n > 0) {
    ssize_t r = pread(fd, p, n < MAX_IO ? n : MAX_IO, off);
    if (r < 0) {
      if (errno == EINTR) continue;
      return false;
    }
    if (r == 0) return false;
    p += r; n -= (size_t)r; off += r;
  }
  return true;
}

bool write_full(int fd, const void* buf, size_t n, off_t off) {
  const char* p = static_cast<const char*>(buf);
  while (n > 0) {
    ssize_t r = pwrite(fd, p, n < MAX_IO ? n : MAX_IO, off);
    if (r < 0) {
      if (errno == EINTR) continue;
      return false;
    }
    p += r; n -= (size_t)r; off += r;
  }
  return true;
}

bool read_header(int fd, Header& h, std::string& err) {
  char b[64];
  if (!read_full(fd, b, sizeof b, 0)) { err = "cannot read header"; return false; }
  if (std::memcmp(b, MAGIC, 8) != 0) { err = "not a prefetchr matrix file (bad magic)"; return false; }
  std::memcpy(&h.nrow, b + 8, 8);
  std::memcpy(&h.ncol, b + 16, 8);
  std::memcpy(&h.block_rows, b + 24, 8);
  std::memcpy(&h.dtype, b + 32, 4);
  std::memcpy(&h.data_offset, b + 40, 8);
  std::memcpy(&h.lo, b + 48, 8);
  std::memcpy(&h.scale, b + 56, 8);
  if (h.ncol <= 0 || h.block_rows <= 0 || h.dtype < 1 || h.dtype > 3) {
    err = "corrupt header"; return false;
  }
  return true;
}

bool write_header(int fd, const Header& h) {
  std::vector<char> b(DATA_OFFSET, 0);
  std::memcpy(b.data(), MAGIC, 8);
  std::memcpy(b.data() + 8, &h.nrow, 8);
  std::memcpy(b.data() + 16, &h.ncol, 8);
  std::memcpy(b.data() + 24, &h.block_rows, 8);
  std::memcpy(b.data() + 32, &h.dtype, 4);
  std::memcpy(b.data() + 40, &h.data_offset, 8);
  std::memcpy(b.data() + 48, &h.lo, 8);
  std::memcpy(b.data() + 56, &h.scale, 8);
  return write_full(fd, b.data(), b.size(), 0);
}

const char* path_arg(SEXP s) {
  if (!Rf_isString(s) || Rf_length(s) != 1) Rf_error("path must be a single string");
  return CHAR(STRING_ELT(s, 0));
}

// ---------------------------------------------------------------- stream

struct Slot {
  std::vector<char> raw;
  std::vector<double> buf;
  int64_t ready_pos = -1;  // plan position held, -1 = free
  int64_t nr = 0, row0 = 0, chunk = 0;
};

struct Stream {
  int fd = -1;
  Header h;
  int64_t chunk_rows = 0;
  int depth = 2;
  bool sync = false;  // depth 0: no prefetch, read on the R thread
  std::vector<int64_t> order;  // the read plan: chunk indices, 0-based
  std::vector<Slot> slots;
  std::vector<std::thread> threads;
  std::mutex mu;
  std::condition_variable cv;
  std::atomic<int64_t> next_pos{0};
  int64_t consumed = 0;  // guarded by mu
  bool stop = false;     // guarded by mu
  std::string error;     // guarded by mu
  std::atomic<int64_t> bytes{0}, io_ns{0}, conv_ns{0};
  double wait_s = 0, copy_s = 0;  // R thread only

  ~Stream() { shutdown(); }
  void shutdown() {
    {
      std::lock_guard<std::mutex> lk(mu);
      stop = true;
    }
    cv.notify_all();
    for (auto& t : threads)
      if (t.joinable()) t.join();
    threads.clear();
    if (fd >= 0) { close(fd); fd = -1; }
  }
};

void fill_slot(Stream* s, Slot& sl, int64_t chunk) {
  const Header& h = s->h;
  const int64_t es = esize(h.dtype);
  const int64_t row0 = chunk * s->chunk_rows;
  const int64_t nr = std::min(s->chunk_rows, h.nrow - row0);
  const size_t len = (size_t)(nr * h.ncol * es);
  auto t0 = Clock::now();
  if (!read_full(s->fd, sl.raw.data(), len, (off_t)(h.data_offset + row0 * h.ncol * es))) {
    std::lock_guard<std::mutex> lk(s->mu);
    if (s->error.empty()) s->error = std::string("read failed: ") + std::strerror(errno);
    return;
  }
  auto t1 = Clock::now();
  // Reorder file blocks (each column-major nb x ncol) into one nr x ncol chunk.
  double* out = sl.buf.data();
  const int64_t br = h.block_rows, nc = h.ncol;
  for (int64_t r = 0; r < nr; r += br) {
    const int64_t nb = std::min(br, nr - r);
    const char* src = sl.raw.data() + (size_t)(r * nc * es);
    if (h.dtype == 2) {
      const float* f = reinterpret_cast<const float*>(src);
      for (int64_t j = 0; j < nc; ++j) {
        double* o = out + r + j * nr;
        const float* fi = f + j * nb;
        for (int64_t i = 0; i < nb; ++i) o[i] = (double)fi[i];
      }
    } else if (h.dtype == 3) {
      const uint16_t* u = reinterpret_cast<const uint16_t*>(src);
      const double lo = h.lo, sc = h.scale;
      for (int64_t j = 0; j < nc; ++j) {
        double* o = out + r + j * nr;
        const uint16_t* ui = u + j * nb;
        for (int64_t i = 0; i < nb; ++i) o[i] = ui[i] == U16_NA ? NA_REAL : lo + ui[i] * sc;
      }
    } else {
      const double* d = reinterpret_cast<const double*>(src);
      for (int64_t j = 0; j < nc; ++j)
        std::memcpy(out + r + j * nr, d + j * nb, (size_t)nb * sizeof(double));
    }
  }
  auto t2 = Clock::now();
  sl.nr = nr; sl.row0 = row0; sl.chunk = chunk;
  s->bytes += (int64_t)len;
  s->io_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count();
  s->conv_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count();
}

void io_loop(Stream* s) {
  const int64_t n = (int64_t)s->order.size();
  for (;;) {
    const int64_t p = s->next_pos.fetch_add(1);
    if (p >= n) return;
    Slot& sl = s->slots[(size_t)(p % s->depth)];
    {
      std::unique_lock<std::mutex> lk(s->mu);
      // Slot p % depth is free once position p - depth has been consumed.
      s->cv.wait(lk, [&] { return s->stop || p - s->consumed < s->depth; });
      if (s->stop) return;
    }
    fill_slot(s, sl, s->order[(size_t)p]);
    {
      std::lock_guard<std::mutex> lk(s->mu);
      sl.ready_pos = p;
    }
    s->cv.notify_all();
  }
}

void stream_finalizer(SEXP xp) {
  Stream* s = static_cast<Stream*>(R_ExternalPtrAddr(xp));
  if (s) {
    delete s;
    R_ClearExternalPtr(xp);
  }
}

Stream* get_stream(SEXP xp) {
  if (TYPEOF(xp) != EXTPTRSXP) Rf_error("not a stream");
  Stream* s = static_cast<Stream*>(R_ExternalPtrAddr(xp));
  if (!s) Rf_error("stream is closed");
  return s;
}

}  // namespace

extern "C" {

SEXP pf_header(SEXP path) {
  int fd = open(path_arg(path), O_RDONLY);
  if (fd < 0) Rf_error("cannot open %s: %s", path_arg(path), std::strerror(errno));
  Header h;
  std::string err;
  bool ok = read_header(fd, h, err);
  close(fd);
  if (!ok) Rf_error("%s", err.c_str());
  const char* nm[] = {"nrow", "ncol", "block_rows", "dtype", "data_offset", "lo", "scale", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, nm));
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal((double)h.nrow));
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal((double)h.ncol));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal((double)h.block_rows));
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(h.dtype));
  SET_VECTOR_ELT(out, 4, Rf_ScalarReal((double)h.data_offset));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(h.lo));
  SET_VECTOR_ELT(out, 6, Rf_ScalarReal(h.scale));
  UNPROTECT(1);
  return out;
}

SEXP pf_create(SEXP path, SEXP ncol, SEXP block_rows, SEXP dtype, SEXP lo, SEXP scale) {
  Header h;
  h.nrow = 0;
  h.ncol = (int64_t)Rf_asReal(ncol);
  h.block_rows = (int64_t)Rf_asReal(block_rows);
  h.dtype = Rf_asInteger(dtype);
  h.lo = Rf_asReal(lo); h.scale = Rf_asReal(scale);
  if (h.ncol <= 0 || h.block_rows <= 0 || h.dtype < 1 || h.dtype > 3 || !(h.scale > 0))
    Rf_error("invalid ncol, block_rows or dtype");
  int fd = open(path_arg(path), O_RDWR | O_CREAT | O_TRUNC, 0644);
  if (fd < 0) Rf_error("cannot create %s: %s", path_arg(path), std::strerror(errno));
  bool ok = write_header(fd, h);
  close(fd);
  if (!ok) Rf_error("cannot write header");
  return R_NilValue;
}

// Write rows [row0, row0 + nrow(x)) of a column-major double matrix.
// row0 must start a block; every block except the file's last must be full.
SEXP pf_write_rows(SEXP path, SEXP row0_, SEXP x) {
  if (!Rf_isReal(x) || !Rf_isMatrix(x)) Rf_error("x must be a double matrix");
  int fd = open(path_arg(path), O_RDWR);
  if (fd < 0) Rf_error("cannot open %s: %s", path_arg(path), std::strerror(errno));
  Header h;
  std::string err;
  if (!read_header(fd, h, err)) { close(fd); Rf_error("%s", err.c_str()); }
  const int64_t row0 = (int64_t)Rf_asReal(row0_);
  const int64_t nr = Rf_nrows(x), nc = Rf_ncols(x);
  if (nc != h.ncol) { close(fd); Rf_error("x has %lld columns, file has %lld", (long long)nc, (long long)h.ncol); }
  if (row0 % h.block_rows != 0) { close(fd); Rf_error("row0 must be a multiple of block_rows"); }
  const int64_t es = esize(h.dtype), br = h.block_rows;
  const double* X = REAL(x);
  std::vector<char> tmp((size_t)(std::min(br, nr) * nc * es));
  bool ok = true;
  double clipped = 0;
  for (int64_t r = 0; r < nr && ok; r += br) {
    const int64_t nb = std::min(br, nr - r);
    if (h.dtype == 2) {
      float* f = reinterpret_cast<float*>(tmp.data());
      for (int64_t j = 0; j < nc; ++j)
        for (int64_t i = 0; i < nb; ++i) f[i + j * nb] = (float)X[r + i + j * nr];
    } else if (h.dtype == 3) {
      uint16_t* u = reinterpret_cast<uint16_t*>(tmp.data());
      const double lo = h.lo, inv = 1.0 / h.scale;
      for (int64_t j = 0; j < nc; ++j)
        for (int64_t i = 0; i < nb; ++i) {
          double v = X[r + i + j * nr];
          if (std::isnan(v)) { u[i + j * nb] = U16_NA; continue; }
          double q = std::nearbyint((v - lo) * inv);
          if (q < 0) { q = 0; clipped++; } else if (q > 65534) { q = 65534; clipped++; }
          u[i + j * nb] = (uint16_t)q;
        }
    } else {
      double* d = reinterpret_cast<double*>(tmp.data());
      for (int64_t j = 0; j < nc; ++j) std::memcpy(d + j * nb, X + r + j * nr, (size_t)nb * 8);
    }
    ok = write_full(fd, tmp.data(), (size_t)(nb * nc * es), (off_t)(h.data_offset + (row0 + r) * nc * es));
  }
  close(fd);
  if (!ok) Rf_error("write failed: %s", std::strerror(errno));
  return Rf_ScalarReal(clipped);
}

SEXP pf_set_nrow(SEXP path, SEXP nrow_) {
  int fd = open(path_arg(path), O_RDWR);
  if (fd < 0) Rf_error("cannot open %s", path_arg(path));
  Header h;
  std::string err;
  if (!read_header(fd, h, err)) { close(fd); Rf_error("%s", err.c_str()); }
  h.nrow = (int64_t)Rf_asReal(nrow_);
  bool ok = write_header(fd, h) &&
            ftruncate(fd, (off_t)(h.data_offset + h.nrow * h.ncol * esize(h.dtype))) == 0;
  close(fd);
  if (!ok) Rf_error("cannot finalize file");
  return R_NilValue;
}

SEXP pf_stream_open(SEXP path, SEXP chunk_rows_, SEXP depth_, SEXP threads_, SEXP nocache_, SEXP order_) {
  Stream* s = new Stream();
  s->fd = open(path_arg(path), O_RDONLY);
  if (s->fd < 0) { delete s; Rf_error("cannot open %s: %s", path_arg(path), std::strerror(errno)); }
  std::string err;
  if (!read_header(s->fd, s->h, err)) { delete s; Rf_error("%s", err.c_str()); }
#ifdef __APPLE__
  if (Rf_asLogical(nocache_) == TRUE) fcntl(s->fd, F_NOCACHE, 1);
#endif
  s->chunk_rows = (int64_t)Rf_asReal(chunk_rows_);
  s->sync = Rf_asInteger(depth_) <= 0;
  s->depth = std::max(1, Rf_asInteger(depth_));
  const int nthreads = std::max(1, std::min(Rf_asInteger(threads_), s->depth));
  if (s->chunk_rows <= 0 || (s->chunk_rows % s->h.block_rows != 0 && s->chunk_rows < s->h.nrow)) {
    delete s; Rf_error("chunk_rows must be a positive multiple of block_rows");
  }
  const int64_t nchunks = s->h.nrow == 0 ? 0 : (s->h.nrow + s->chunk_rows - 1) / s->chunk_rows;
  const R_xlen_t n = Rf_xlength(order_);
  const double* o = REAL(order_);
  s->order.resize((size_t)n);
  for (R_xlen_t i = 0; i < n; ++i) {
    int64_t c = (int64_t)o[i];
    if (c < 0 || c >= nchunks) { delete s; Rf_error("chunk index out of range"); }
    s->order[(size_t)i] = c;
  }
  const int64_t rows = std::min(s->chunk_rows, std::max<int64_t>(s->h.nrow, 1));
  s->slots.resize((size_t)s->depth);
  try {
    for (auto& sl : s->slots) {
      sl.raw.resize((size_t)(rows * s->h.ncol * esize(s->h.dtype)));
      sl.buf.resize((size_t)(rows * s->h.ncol));
    }
    if (!s->sync)
      for (int i = 0; i < nthreads; ++i) s->threads.emplace_back(io_loop, s);
  } catch (...) {
    const double mb = (double)rows * s->h.ncol * (8 + esize(s->h.dtype)) / 1048576.0;
    const int d = s->depth;
    delete s;
    Rf_error("cannot allocate prefetch buffers (%d x %.1f MB)", d, mb);
  }
  SEXP xp = PROTECT(R_MakeExternalPtr(s, R_NilValue, R_NilValue));
  R_RegisterCFinalizerEx(xp, stream_finalizer, TRUE);
  UNPROTECT(1);
  return xp;
}

SEXP pf_stream_next(SEXP xp) {
  Stream* s = get_stream(xp);
  int64_t p;
  {
    std::lock_guard<std::mutex> lk(s->mu);
    p = s->consumed;
  }
  if (p >= (int64_t)s->order.size()) return R_NilValue;
  Slot& sl = s->slots[(size_t)(p % s->depth)];
  auto t0 = Clock::now();
  char errbuf[512];
  if (s->sync) {  // synchronous read: R waits for the whole read
    fill_slot(s, sl, s->order[(size_t)p]);
    if (!s->error.empty()) {
      std::snprintf(errbuf, sizeof errbuf, "%s", s->error.c_str());
      Rf_error("%s", errbuf);
    }
    sl.ready_pos = p;
  }
  for (;;) {
    bool ready, failed;
    {
      std::unique_lock<std::mutex> lk(s->mu);
      s->cv.wait_for(lk, std::chrono::milliseconds(50),
                     [&] { return sl.ready_pos == p || !s->error.empty(); });
      ready = sl.ready_pos == p;
      failed = !s->error.empty();
      if (failed) std::snprintf(errbuf, sizeof errbuf, "%s", s->error.c_str());
    }
    if (failed) Rf_error("%s", errbuf);
    if (ready) break;
    R_CheckUserInterrupt();
  }
  auto t1 = Clock::now();
  SEXP m = PROTECT(Rf_allocMatrix(REALSXP, (int)sl.nr, (int)s->h.ncol));
  std::memcpy(REAL(m), sl.buf.data(), (size_t)(sl.nr * s->h.ncol) * sizeof(double));
  Rf_setAttrib(m, Rf_install("row_start"), Rf_ScalarReal((double)(sl.row0 + 1)));
  Rf_setAttrib(m, Rf_install("chunk"), Rf_ScalarReal((double)(sl.chunk + 1)));
  auto t2 = Clock::now();
  {
    std::lock_guard<std::mutex> lk(s->mu);
    sl.ready_pos = -1;
    s->consumed++;
  }
  s->cv.notify_all();
  s->wait_s += secs(t0, t1);
  s->copy_s += secs(t1, t2);
  UNPROTECT(1);
  return m;
}

SEXP pf_stream_close(SEXP xp) {
  if (TYPEOF(xp) == EXTPTRSXP) stream_finalizer(xp);
  return R_NilValue;
}

SEXP pf_stream_stats(SEXP xp) {
  Stream* s = get_stream(xp);
  const char* nm[] = {"chunks", "bytes", "io_seconds", "convert_seconds", "wait_seconds", "copy_seconds", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, nm));
  int64_t consumed;
  {
    std::lock_guard<std::mutex> lk(s->mu);
    consumed = s->consumed;
  }
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal((double)consumed));
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal((double)s->bytes.load()));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(s->io_ns.load() / 1e9));
  SET_VECTOR_ELT(out, 3, Rf_ScalarReal(s->conv_ns.load() / 1e9));
  SET_VECTOR_ELT(out, 4, Rf_ScalarReal(s->wait_s));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(s->copy_s));
  UNPROTECT(1);
  return out;
}

SEXP pf_sysinfo_c() {
  double total = NA_REAL, avail = NA_REAL, swap_used = NA_REAL;
  int logical = NA_INTEGER, physical = NA_INTEGER, perf = NA_INTEGER, eff = NA_INTEGER;
#ifdef __APPLE__
  uint64_t memsize = 0;
  size_t len = sizeof memsize;
  if (sysctlbyname("hw.memsize", &memsize, &len, nullptr, 0) == 0) total = (double)memsize;
  auto geti = [](const char* name) {
    int v = 0;
    size_t l = sizeof v;
    return sysctlbyname(name, &v, &l, nullptr, 0) == 0 ? v : NA_INTEGER;
  };
  logical = geti("hw.logicalcpu");
  physical = geti("hw.physicalcpu");
  perf = geti("hw.perflevel0.physicalcpu");
  eff = geti("hw.perflevel1.physicalcpu");
  vm_statistics64_data_t vm;
  mach_msg_type_number_t cnt = HOST_VM_INFO64_COUNT;
  vm_size_t page = 0;
  if (host_page_size(mach_host_self(), &page) == KERN_SUCCESS &&
      host_statistics64(mach_host_self(), HOST_VM_INFO64, (host_info64_t)&vm, &cnt) == KERN_SUCCESS)
    avail = (double)(vm.free_count + vm.inactive_count + vm.purgeable_count + vm.speculative_count) * page;
  struct xsw_usage sw;
  len = sizeof sw;
  if (sysctlbyname("vm.swapusage", &sw, &len, nullptr, 0) == 0) swap_used = (double)sw.xsu_used;
#else
  long pages = sysconf(_SC_PHYS_PAGES), psz = sysconf(_SC_PAGE_SIZE);
  if (pages > 0 && psz > 0) total = (double)pages * psz;
  logical = (int)sysconf(_SC_NPROCESSORS_ONLN);
  FILE* f = std::fopen("/proc/meminfo", "r");
  if (f) {
    char line[256];
    while (std::fgets(line, sizeof line, f)) {
      long kb;
      if (std::sscanf(line, "MemAvailable: %ld kB", &kb) == 1) avail = kb * 1024.0;
    }
    std::fclose(f);
  }
#endif
  const char* nm[] = {"total_ram", "available_ram", "swap_used", "logical_cores",
                      "physical_cores", "performance_cores", "efficiency_cores", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, nm));
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal(total));
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(avail));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(swap_used));
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(logical));
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(physical));
  SET_VECTOR_ELT(out, 5, Rf_ScalarInteger(perf));
  SET_VECTOR_ELT(out, 6, Rf_ScalarInteger(eff));
  UNPROTECT(1);
  return out;
}

#ifdef __APPLE__
SEXP pf_gpu_info();
SEXP pf_gpu_ols(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP pf_gpu_perm(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP pf_gpu_flperm(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
#endif

static const R_CallMethodDef CallEntries[] = {
#ifdef __APPLE__
    {"pf_gpu_info", (DL_FUNC)&pf_gpu_info, 0},
    {"pf_gpu_ols", (DL_FUNC)&pf_gpu_ols, 8},
    {"pf_gpu_perm", (DL_FUNC)&pf_gpu_perm, 8},
    {"pf_gpu_flperm", (DL_FUNC)&pf_gpu_flperm, 12},
#endif
    {"pf_header", (DL_FUNC)&pf_header, 1},
    {"pf_create", (DL_FUNC)&pf_create, 6},
    {"pf_write_rows", (DL_FUNC)&pf_write_rows, 3},
    {"pf_set_nrow", (DL_FUNC)&pf_set_nrow, 2},
    {"pf_stream_open", (DL_FUNC)&pf_stream_open, 6},
    {"pf_stream_next", (DL_FUNC)&pf_stream_next, 1},
    {"pf_stream_close", (DL_FUNC)&pf_stream_close, 1},
    {"pf_stream_stats", (DL_FUNC)&pf_stream_stats, 1},
    {"pf_sysinfo_c", (DL_FUNC)&pf_sysinfo_c, 0},
    {nullptr, nullptr, 0}};

void R_init_prefetchr(DllInfo* dll) {
  R_registerRoutines(dll, nullptr, CallEntries, nullptr, nullptr);
  R_useDynamicSymbols(dll, FALSE);
}

}  // extern "C"
