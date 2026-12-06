# prefetchr：SSD 分塊串流＋預取的 R 套件

把大型數值矩陣（例如甲基化 beta 值）放在 SSD 上，不整個載入記憶體；只把「快要被計算的那一塊」先讀進來，讓記憶體只放真正有用的資料，同時用滿所有 CPU 核心。

## 運作方式

```
SSD（.pfm 檔，依列分塊連續存放）
  │  背景 C++ 執行緒照「讀取計畫」先讀下一塊，並轉成 double（不佔 R 的時間）
  ▼
記憶體：每個 worker 只放 2～3 塊（正在算的那塊＋預先載入的下一塊）
  │
  ▼
CPU：多個 R worker 同時計算，動態排程（M4 的效能核心和節能核心快慢不同）
```

- **不需要猜：** 分析程式的讀取順序是事先知道的（讀取計畫），所以背景執行緒永遠讀的就是「下一塊」，準確率 100%。
- **自動配置 `pf_plan()`：** 實測 SSD 讀取速度、你的函式每塊的計算時間、多核心同時跑時的實際效率、函式需要的暫存記憶體，再決定區塊大小、worker 數、預取深度、要不要用系統快取。記憶體不夠時會自動減少 worker，不會超出預算。
- **不污染記憶體：** 檔案比可用記憶體大時，讀取會繞過系統快取（macOS `F_NOCACHE`）。

## 安裝

```bash
R CMD INSTALL /Users/frank_mini/Documents/ChatGPT/project/R-Stream/prefetchr_0.4.0.tar.gz
```

套件檔 `prefetchr_0.4.0.tar.gz` 可以複製到其他 Mac 上安裝（需要 Xcode Command Line Tools）。前處理要另外裝 sesame、wateRmelon，交叉驗證要裝 glmnet，limma 函式要裝 limma。

## 用法

```r
library(prefetchr)

# 1. 轉檔（只做一次）：記憶體裡的矩陣，或很大的 csv / csv.gz（分段讀，不整個載入）
f <- pfm_write(beta, "beta.pfm")                       # 預設 float32，省一半空間
f <- pfm_import_text("GSE237100_betas_blood.csv.gz", "gse237100.pfm")

# 2. 任何逐列的計算：自動配置、預取、多核心
r <- pf_apply(f, function(m) matrixStats::rowMeans2(m, na.rm = TRUE), verbose = TRUE)

# 3. 甲基化常用：兩組 Welch t 檢定、limma
st  <- pf_rowstats(f, group)                           # mean、delta、t、p
fit <- limma::eBayes(pf_lmfit(f, design, transform = function(b) log2(b / (1 - b))))
limma::topTable(fit, coef = 2)

# 4. 轉換後另存新檔（例如 beta → M 值），一樣串流
mv <- pf_map(f, function(b) log2(b / (1 - b)), "mvalue.pfm")

# 想先看配置：
pf_plan(f, my_fun)
```

`FUN` 收到的是一般的 double 矩陣（一段連續的列，帶列名、欄名；屬性 `row_start` 是第一列的列號），所以現有的程式碼幾乎不用改。

## 實驗結果（Apple M4，10 核心，16 GB，內建 SSD）

合成甲基化資料，866,000 個位點（EPIC 規模）。每個設定都在獨立的 R 行程裡跑。

**大資料：866,000 × 3,000（SSD 上 10.4 GB；載入成 double 要 20.8 GB，記憶體放不下）**

| 工作 | 無預取（單核心） | 有預取（單核心） | `pf_plan` 自動配置 | 加速 | CPU 使用率 |
|---|---:|---:|---:|---:|---:|
| limma（M 值＋lmFit） | 47.0 秒 | 42.3 秒 | **12.3 秒** | **3.8 倍** | 89% |
| Welch t 檢定 | 22.4 秒 | 16.6 秒 | **4.5 秒** | **5.0 倍** | 73%（已接近 SSD 上限 2.3 GB/s） |

**小資料：866,000 × 400（SSD 上 1.4 GB）**

| 工作 | 傳統：全部載入記憶體 | 無預取 | 有預取 | 自動配置 |
|---|---:|---:|---:|---:|
| Welch t 檢定 | 4.8 秒，峰值 6.5 GB | 2.6 秒 | 2.4 秒 | **1.2 秒** |
| limma | **失敗**（swap 20 秒後超過 R 的 16 GB 上限） | 6.4 秒 | 5.6 秒 | **2.7 秒** |

所有設定的結果檢查碼（checksum）完全相同。

**真實資料驗證**

| 資料 | 比較 | 結果 |
|---|---|---|
| GSE50409（21,841 × 417，含 41,428 個缺值），`blood_pipeline.R` 主模型 | `pf_lmfit` vs 記憶體內 limma | float64：t、p **完全相同**（差異 0）；float32：差異約 5e-6；FDR < 0.05 都是同樣 821 個位點 |
| GSE237100（866,091 × 88 EPIC） | 串流 vs `fread` 全部載入 | 平均數、標準差差異約 1e-8；峰值記憶體 1.07 GB vs 2.11 GB |

## GPU 後端（Apple Metal）

GPU 版本讀的是 SSD 上的 float32 區塊：背景執行緒用 `pread` 直接讀進 GPU 的共用記憶體（蘋果統一記憶體，不轉成 double、不複製），GPU 計算第 k 塊時，SSD 已經在讀第 k+1 塊。

```r
pf_gpu_info()                                    # Apple M4、統一記憶體
fit  <- limma::eBayes(pf_gpu_lmfit(f, design))   # beta → M 值 → OLS，回傳 MArrayLM
perm <- pf_gpu_permtest(f, group, B = 1000)      # 置換檢定（Welch t），p = (count + 1) / (B + 1)
perm_cpu <- pf_permtest(f, group, B = 1000)      # 同樣的置換、同樣的演算法，CPU double 版（驗證用）
```

- **limma（OLS）：** 每個位點一個 GPU 執行緒，一次完成 beta → M、係數、殘差變異數。用 float32 加 Kahan 補償加法。有缺值的列會自動交回 CPU 用 limma 重算。
- **置換檢定：** 先把每列置中，再用兩個大型矩陣乘法（MPS GEMM）一次算出所有置換的組內總和與平方和，最後在 GPU 上算 Welch t 並計數。
- **限制：** 檔案必須是 float32 或 uint16；設計矩陣最多 16 個係數；置換檢定遇到含缺值的列會回傳 NA。

### GPU 實驗結果（10.4 GB，866,000 × 3,000，機器閒置時）

| 工作 | CPU 10 核心 | GPU | 加速 | GPU 版用掉的 CPU 時間 |
|---|---:|---:|---:|---:|
| limma（M 值＋線性模型） | 15.5 秒（`pf_lmfit`） | **4.6 秒** | **3.3 倍** | 0.7 秒（CPU 版 116 秒） |
| 置換檢定 B = 1,000 | 133.7 秒（`pf_permtest`，多執行緒 BLAS） | **5.2 秒** | **26 倍** | 0.9 秒 |
| 置換檢定 B = 1,000（1.4 GB 小資料） | 28.3 秒 | **1.4 秒** | **20 倍** | — |

- **limma 已經碰到 SSD 上限：** GPU 實際忙碌只有 1.45 秒，其餘時間在等 SSD（2.27 GB/s）。要再快只能換更快的儲存裝置，或讓資料留在記憶體裡重複使用。
- **置換檢定：** GPU 忙碌 4.06 秒完成約 1.04×10¹³ 次浮點運算（約 2.6 TFLOPS），和 SSD 讀取時間幾乎完全重疊。
- **正確性（逐列比對）：**
  - limma 係數最大差異 1.1e-6（係數標準差的三萬分之一）。
  - 置換計數 99.7% 完全相同，其餘最多差 2 次（共 1,000 次），屬於 float32 在邊界上的平手。
  - 強顯著位點（p < 0.002）GPU、CPU 都是 1,768 個。
  - 測試資料上，eBayes 的 p 值最大差異 3.9e-6，FDR < 0.05 的位點集合完全相同。

**怎麼選：** 計算重、或同一份資料要重複算很多次（置換、bootstrap、交叉驗證）→ GPU；輕量的逐列統計（已被 SSD 卡住）→ CPU 版就夠，GPU 也不會更快。

## 甲基化專用函式

### `pf_preprocess_idat()`：IDAT 前處理，自動控制記憶體

步驟和專案的 `preprocess_idat.R`、`preprocess_controls.R` 相同：SeSAMe `prepSesame("QCDPB")`、pOOBAH 偵測失敗率、推斷性別、BMIQ。結果直接寫成 `.pfm` 檔，另外產生 `<檔名>.sampleqc.csv`。

```r
pre <- sesame::searchIDATprefixes("data/idat/geo/GSE237100")
x <- pf_preprocess_idat(pre, "GSE237100.pfm", platform = "EPIC")
attr(x, "qc")              # 每個樣本的偵測失敗率、缺值比例、推斷性別、BMIQ 是否成功
```

- **先量再開：** 先跑 1 個樣本，量出它多用多少記憶體，再用「可用記憶體 × 50% ÷ 每個樣本的用量」決定 worker 數。原本固定開 8 個，每個約 1～2.5 GB，16 GB 的機器會用到 swap。
- **可重現：** BMIQ 每次會隨機抽 50,000 個位點來擬合，所以原本的流程同一個樣本跑兩次結果不同（最大差約 2.5e-4）。這裡每個樣本固定亂數種子（`seed + i`），跑兩次結果完全相同。
- **可中斷：** 中途停掉的話，重跑時會略過已經完成的樣本。
- **實測（GSE237100 全部 88 個 EPIC 樣本，外接硬碟）：** 5.4 分鐘，原本紀錄是 39.2 分鐘。自動開 5 個 worker，整個行程樹的記憶體峰值 9.9 GB，swap 沒有增加。
- **與原流程比對：** BMIQ 之前的步驟差異為 0。加上 BMIQ 後，與舊 rds 的位點中位差 2e-4，跟 BMIQ 自己重跑一次的差距相同。

### `pf_nested_cv()`：平行巢狀交叉驗證

設計和 `blood_model.py` 相同：依晶片分組、依組別分層，外層 5 折 × 重複 5 次，內層 3 折選參數。在訓練折內用 Welch |t| 挑前 K 個位點，再跑 elastic-net 邏輯斯迴歸（glmnet，`C` 的意義和 scikit-learn 相同）。

```r
r <- pf_nested_cv(beta, y, groups = chip, covariates = cells, mode = "methyl")   # "resid"、"methyl+cov"
r$mean_auc; r$chosen; r$final$features
```

- **前處理只算一次：** 每個切分的補值、細胞殘差、位點排序只算一次，所有 K 共用。同一個 K 的所有 C 用一條 glmnet 路徑一次算完。
- **平行：** 外層的折 × 重複分給所有核心，worker 數同樣受記憶體上限控制。
- **實測（GSE50409，428 人 × 22,482 位點，7 個 worker）：** 每個模型 0.6 分鐘，Python 版每個模型約 3.5 分鐘。AUC：methyl 0.765（Python 0.762）、methyl+cells 0.759（0.754）、resid 0.769（0.749）。分折方式和求解器跟 scikit-learn 不同，所以數字不會完全一樣。

### 主線分析實測（`bladder_blood_analysis.R`，326,122 位點 × 314 人，11 個係數）

| 工作 | 原本（記憶體內 limma） | `pf_lmfit`（CPU） | `pf_gpu_lmfit`（GPU） |
|---|---:|---:|---:|
| 主模型 limma | 10.5 秒 | 10.1 秒 | **0.6 秒（17 倍）** |
| 結果 | — | t、p 完全相同 | FDR < 0.05 同樣 189,862 個位點，p 最大差 2e-6 |
| 置換檢定 B = 1,000 | — | 15.9 秒 | **0.4 秒** |

資料放得進記憶體時，CPU 串流版不會比較快，但 GPU 版會。陰性對照腳本要跑 14 次 limma，每次都能省下約 10 秒。

## 加共變數的置換檢定、16 位元儲存、分塊 PCA（0.3.0）

### `pf_permtest_lm()`：校正年齡、白血球比例的置換檢定

```r
X <- model.matrix(~ group + age + sex + B + NK + CD4T + CD8T + Mono + Neutro + smoke_score, meta)
r <- pf_permtest_lm(f, X, coef = "groupcase", B = 1000)   # t、count、p = (count + 1) / (B + 1)
```

- **方法（Freedman–Lane）：** 先用「只有共變數」的模型算殘差，打亂殘差後加回配適值，再用完整模型算組別的 t。對照是「共變數相同、只有組別無關」的情況，所以能校正年齡、白血球比例、抽菸這類干擾。
- **算法：** 所有置換的統計量都可以寫成「置中後的資料 × 一個事先算好的矩陣」，所以每個區塊只要一次矩陣乘法（GPU 用 MPS GEMM，CPU 用 BLAS）。
- **驗證：** t 值和 `lm()` 相同（差異 < 1e-8）。置換計數和逐一用 `lm` 跑的 Freedman–Lane 完全相同。GPU 和 CPU 的計數 99.99% 相同，其餘最多差 1。
- **主線實測（326,122 位點 × 314 人，11 個係數，B = 1,000）：** GPU **1.2 秒**，CPU 115 秒，快了 96 倍。
- **注意：** 主線有 129,085 個位點在 1,000 次置換中一次都沒被超過，p 值都卡在最小值 1/1001。位點這麼多時，要做多重檢定校正就需要更多次置換（例如 B = 10⁵），或改看 limma 的 p 值，置換檢定只拿來確認候選位點。

### `dtype = "uint16"`：16 位元儲存，讀取量減半

```r
f16 <- pfm_write(beta, "beta16.pfm", dtype = "uint16")                 # beta 值，範圍預設 [0, 1]
m16 <- pf_map(f, function(m) m, "beta16.pfm", dtype = "uint16")        # 現有的 .pfm 直接轉
mv  <- pfm_write(M, "m16.pfm", dtype = "uint16", range = c(-10, 10))   # 其他範圍要自己指定
```

- **格式：** 定點數，值 = 下限 + u × 間距，u 介於 0～65,534；65,535 代表缺值。beta 值的間距是 1.5e-5，捨入誤差最多 7.6e-6，比晶片本身的量測誤差（約 0.01）小 1,000 倍以上。超出範圍的值會被截斷，並發出警告。
- **用得到的地方：** `pf_apply` 等 CPU 函式，以及所有 GPU 函式（GPU 直接讀 16 位元，在 GPU 上解碼）。
- **10.4 GB 資料實測（866,000 × 3,000）：** 檔案從 10.4 GB 變成 5.2 GB。GPU limma 從 4.8～5.8 秒降到 **1.9 秒**（冷讀）。加 1 個共變數的置換檢定 B = 1,000 是 4.3 秒。CPU 的 Welch t 沒有變快（5.3 秒 vs 5.7 秒），因為那個工作的瓶頸已經是 CPU，不是 SSD。
- **精度（主線真實資料，GPU limma）：** logFC 最大差 5e-4。FDR < 0.05 的位點，float32 是 189,862 個，uint16 是 189,859 個；32.6 萬個位點裡有 15 個（0.005%）落在門檻邊緣而翻轉。需要逐位元一致時，請用 float32 或 float64。
- **極端值的精度：** beta 很接近 0 或 1 時，轉成 M 值會放大捨入誤差。在 beta = 0.001 附近，M 值誤差約 0.01，這也是合成資料上係數差異達到 3e-3 的原因。

### `pf_pca()`、`pf_cor()`、`pf_rowvars()`：需要看完整份資料的計算

```r
pc <- pf_pca(f, k = 5, top = 20000, transform = "M")   # 同 prcomp(t(M[最變異的 2 萬列, ]))
cr <- pf_cor(f, transform = "M")                       # 樣本 × 樣本相關矩陣
```

- **做法：** PCA 只需要樣本 × 樣本的矩陣（n × n）。逐塊把每列置中後累加起來，再做特徵分解，所以記憶體只要 n × n，不管位點有多少。`top` 會先跑一遍，挑出最變異的列；`rotation = TRUE` 會再跑一遍，算出位點負荷。
- **驗證：** 和 `prcomp`、`cor`、`cov` 結果相同（sdev 相對差 8e-16）。
- **主線實測：** 記憶體內的 `prcomp` 5.3 秒，`pf_pca` 23.1 秒（要讀兩遍）。資料放得進記憶體時，原本的做法比較快；`pf_pca` 是給放不進記憶體的資料用的。樣本相關矩陣（314 × 314）12.8 秒。

## 移植常用甲基化套件、讓 AI 自動使用（0.4.0）

| 原本的函式 | prefetchr | 和原本比對 | 實測（Apple M4） |
|---|---|---|---|
| `sva::ComBat` | `pf_combat(x, batch, mod, path)` | 差 1e-16（float64） | 20 萬 × 100：5.6 秒 vs 30.1 秒；記憶體 0.8 vs 2.8 GB |
| `bumphunter::bumphunter`（DMR） | `pf_dmr(x, design, coef, chr, pos, B)` | 區域與 p 值相同 | 20 萬 × 100、B=100：8.3 秒 vs 65.1 秒 |
| `EpiDISH::epidish`（細胞比例） | `pf_celltype(x, ref = "blood")` | 差 ≤ 1.7e-14 | 45 萬 × 200：時間相同；記憶體 175 MB vs 2.4 GB |
| 逐位點 `MASS::rlm`（穩健迴歸） | `pf_rlm(x, design, coef)` | 差 ≤ 5e-14 | 30 萬 × 300：17 秒 vs 約 446 秒 |

限制：`pf_combat` 只有參數法；`pf_dmr` 目前只用 CPU，置換次數 × 位點數的係數矩陣放在記憶體（45 萬 × B=1000 約 3.6 GB）；`pf_rlm` 只支援 method "M" 加 MAD 尺度。

**讓 AI 寫程式時自動用這個套件：** 執行一次 `pf_ai_setup(project = "專案資料夾")`。它會安裝 Claude Code skill（`~/.claude/skills/prefetchr/`，任何專案中碰到大型甲基化矩陣都會自動載入），並在專案的 `CLAUDE.md`、`AGENTS.md`（Codex、Cursor、Gemini CLI 也會讀）加一段說明。重跑會就地更新，`remove = TRUE` 會移除。

## 什麼時候會變快、什麼時候不會

- **會：** 資料大（幾 GB 以上）、計算是逐列獨立的（逐探針統計、limma、轉換）。
- **不會：** 資料小（例如 27K 晶片）。測量和開 worker 的固定成本約 0.5 秒，GSE50409 反而從 0.22 秒變成 0.64 秒；這種情況 `pf_plan` 會自動改用單一 worker。
- **需要整份資料的計算：** 樣本相關矩陣和 PCA 已經有分塊版（`pf_cor`、`pf_pca`）。其他需要一次看到全部資料的方法（例如分群），還要另外改寫。
- **第一次轉檔：** `pfm_import_text` 比 data.table 的 `fread` 慢（GSE237100：12.5 秒 vs 3.6 秒），但只需要做一次，之後每次讀取只要 0.4 秒。

## 已知限制

- 平行運算使用 fork（`parallel::mclapply`），只適用 macOS／Linux；Windows 會退回單一 worker。
- 目前的 `src/Makevars` 會連結 Metal 框架，所以套件只能在 macOS 上編譯；要給 Linux 用，需要加 `configure` 判斷平台、只編 CPU 部分。
- float32 儲存約 7 位有效數字；需要逐位元相同時請用 `dtype = "float64"`。
- 多 worker 時的峰值記憶體是把所有行程的 RSS 加總，fork 共享的記憶體被重複計算，所以是上限值。
- 函式本身若會開多執行緒（例如多執行緒 BLAS），再加上多個 worker 可能搶核心。

## 檔案

- `src/prefetchr.cpp`：檔案格式、背景預取執行緒、系統資訊
- `R/plan.R`：自動配置
- `R/apply.R`：`pf_apply`、`pf_map`
- `R/stats.R`：`pf_rowstats`、`pf_lmfit`
- `R/idat.R`：`pf_preprocess_idat`；`R/cv.R`：`pf_nested_cv`；`R/pca.R`：`pf_pca`、`pf_cor`、`pf_rowvars`
- `src/gpu.mm`、`R/gpu.R`：Metal GPU 後端（kernel 原始碼內嵌，執行時編譯，不需要 Xcode）
- `tests/`：`test-basic.R`（31 項）、`test-gpu.R`（GPU 對 CPU）、`test-cv.R`、`test-pca.R`、`test-permlm.R`、`test-u16.R`
- `inst/bench/`：實驗腳本（`make_data.R` 產生資料、`bench_one.R` 單次測試）
- `inst/bench/run_bench.sh`、`memmon.py`：在專案的 R-Stream 資料夾執行，量時間、CPU、整個行程樹的峰值記憶體；`results_M4.csv` 是這次的原始數據；`run_gpu_bench.sh`、`bench_gpu.R`、`results_gpu_M4.csv` 是 GPU 實驗
