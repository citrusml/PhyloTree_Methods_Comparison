# グラフ作成用データ所在・欠損まとめ

## 現在の進捗サマリー（2026-12-02 更新）

- **統合済み CSV**: `graph/all_graph_benchmark_results.csv`（**84,700 行** = 11 条件 × 7 距離 × 100 rep × 11 パイプライン、21.71 MB）
  - 含まれる条件:
    - デフォルト: `default_N32_L500_v06_lba1`
    - Taxa スイープ: `taxa_N16_L500_v06_lba1`, `taxa_N64_L500_v06_lba1`（＋デフォルト `N=32`）
    - 配列長スイープ: `length_N32_L300_v06_lba1`, `length_N32_L1000_v06_lba1`, `length_N32_L1500_v06_lba1`（＋デフォルト `L=500`）
    - NELSI $v$ スイープ: `nelsi_N32_L500_v00_lba1`, `nelsi_N32_L500_v03_lba1`, `nelsi_N32_L500_v10_lba1`（＋デフォルト `v=0.6`）
    - LBA スイープ: `lba_N32_L500_v06_lba3`, `lba_N32_L500_v06_lba5`（＋デフォルト `1x`）
- **未完了（まだ存在しないデータ）**:
  - **Taxa スイープ後半**: `N = 128` (`taxa_N128_L500_v06_lba1`) の 1 条件（`run_scripts/graph_benchmark/run_taxa_128_256.sh` で取得中。※ `N = 256` は当面見送り・`N = 128` までに変更）
  - **追加条件 (`indel = 0.05`)**: `N=32, L=500, v=0.6, LBA=1x, insert_rate=0.05, delete_rate=0.05`（`run_scripts/graph_benchmark/run_indel_005.sh` で取得予定）
  - **追加条件 (`L = 200`, `v = 1.5, 2.0`)**: `L=200`（`run_scripts/graph_benchmark/run_length_200.sh`）、`nelsi_v=1.5, 2.0`（`run_scripts/graph_benchmark/run_nelsi_v_15_20.sh`）で取得予定
  - **追加条件 (`ICS Full`)**: `ICS+G4, indel=0.10`（`run_scripts/graph_benchmark/run_ics_full_default.sh`）および `ICS+G4, indel=0.05`（`run_scripts/graph_benchmark/run_ics_full_indel_005.sh`）で取得予定

---

## 共通デフォルト条件（基準条件）

- **進化距離 ($D$)**: `0.1, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0`
- **Taxa 数 ($N$)**: `32`
- **配列長 ($L$)**: `500`
- **Indel 率 / 時計モデル / LBA**: `indel = 0.1`, `nelsi v = 0.6`, `lba_ratio = 1.0` (`1*`), `100 rep`
- **対象手法（8項目）**:
  1. `MSA+ML`（IQ-TREE 2、モデル推定 / `MFP`）
  2. `MSA+ML`（IQ-TREE 2、モデル指定: 正解モデル `WAG+G4`）※ FastTree ではなく **IQ-TREE 2 が必須**
  3. `MSA+NJ`（`poisson`）
  4. `PSA+NJ`（`global` / Needleman-Wunsch, `poisson`, `BLOSUM62, open = 10, extend = 1`）
  5. `PSA+NJ`（`local` / Smith-Waterman, `poisson`, `BLOSUM62, open = 10, extend = 1`）
  6. `PSA+NJ`（`sss linear` / MMseqs2 local）
  7. `GS`（`poisson`）
  8. `NJ + FastME (NNI+SPR)`（上記 `MSA+NJ` / `PSA+NJ` 各距離行列に対する FastME の NNI+SPR 探索）

> **方針**: Taxa 数・配列長・NELSI $v$・LBA の各比較では、上記のデフォルト条件から**対象パラメータのみを変更したデータ**を使用する。

---

## 軸別 データ所在・欠損状況

### 1. デフォルト条件（$N=32, L=500, v=0.6, \mathrm{LBA}=1\times$）
- **存在するデータ（4手法）**:
  - レプリケート生データ: `/Users/aibarakazuki/JoiningBasedOnAdditivity/benchmark_results.csv`（`n_taxa == 32, nelsi_v == 0.6, indel_rate == 0.1` で 9,800 行）
  - 集計サマリー: `/Users/aibarakazuki/JoiningBasedOnAdditivity/results/nelsi_v06_v10/summary_by_condition.csv`
  - 揃っている手法:
    - `MSA+NJ (poisson)` → `MSA_NJ`
    - `PSA+NJ (poisson, BLOSUM62 open=10 extend=1)` → `Poisson_NJ`
    - `PSA+NJ (sss linear)` → `SSS_Linear_NJ`
    - `GS (poisson)` → `GS_Poisson`
- **存在しないデータ（4手法）**:
  - `PSA+NJ`（`local` / Smith-Waterman, `poisson`）
  - `MSA+ML`（IQ-TREE 2: `MFP`）および `MSA+ML`（IQ-TREE 2: `WAG+G4`）※ `MSA_ML` は FastTree `-wag -gamma` のみ
  - `NJ + FastME (NNI+SPR)`（全距離行列）※ `SSS_Linear_FastME_NNI`（NNI のみ）しか存在しない

---

### 2. Taxa 数スイープ（$N \in \{16, 32, 64, 128, 256\}$, $L=500, v=0.6, \mathrm{LBA}=1\times$）

#### 存在するデータ（$N = 32, 64$ の 4 手法）
- **所在**:
  - `/Users/aibarakazuki/JoiningBasedOnAdditivity/benchmark_results.csv`（`nelsi_v == 0.6, indel_rate == 0.1`, $N \in \{32, 64\}$ で計 19,600 行）
  - `/Users/aibarakazuki/JoiningBasedOnAdditivity/results/nelsi_v06_v10/summary_by_condition.csv`
- **揃っている手法**: `MSA_NJ`, `Poisson_NJ`, `SSS_Linear_NJ`, `GS_Poisson`

#### 存在しないデータ
| 対象範囲 | 欠損しているデータ | 備考 |
| :--- | :--- | :--- |
| **$N = 16, 128, 256$** | **全 7 手法・全距離** | データ自体が未存在 |
| **$N = 32, 64$** | `MSA+ML`（IQ-TREE 2: `MFP` / `WAG+G4`） | FastTree `-wag -gamma` のみ |
| **$N = 32, 64$** | `NJ + FastME (NNI+SPR)`（全距離行列） | `SSS_Linear_FastME_NNI`（NNI のみ）しか存在しない |

---

### 3. 配列長スイープ（$L \in \{300, 500, 1000, 1500\}$, $N=32, v=0.6, \mathrm{LBA}=1\times$）
- **存在するデータ**:
  - **$L = 500$**: デフォルト条件と同一（4 手法が `JoiningBasedOnAdditivity` に存在、IQ-TREE 2 `MSA+ML` と `FastME (NNI+SPR)` が欠損）
- **存在しないデータ**:
  - **$L = 300, 1000, 1500$**: **全 7 手法・全距離**（$v = 0.6$ は $L = 500$ のみ存在）

---

### 4. NELSI $v$ スイープ（$v \in \{0.0, 0.3, 0.6, 1.0\}$, $N=32, L=500, \mathrm{LBA}=1\times$）
- **存在するデータ（$v = 0.0, 0.3, 0.6, 1.0$ 全 4 値・4 手法）**:
  - **所在**: `/Users/aibarakazuki/JoiningBasedOnAdditivity/benchmark_results.csv`（`n_taxa == 32, indel_rate == 0.1`, $v \in \{0.0, 0.3, 0.6, 1.0\}$ で各 `v` 9,800 行、計 39,200 行）および `summary_by_condition.csv`
  - **揃っている手法**: `MSA_NJ`, `Poisson_NJ`, `SSS_Linear_NJ`, `GS_Poisson`
- **存在しないデータ（$v = 0.0, 0.3, 0.6, 1.0$ 共通）**:
  - `MSA+ML`（IQ-TREE 2: `MFP` / `WAG+G4`）※ FastTree `-wag -gamma` のみ
  - `NJ + FastME (NNI+SPR)`（全距離行列）※ `SSS_Linear_FastME_NNI`（NNI のみ）しか存在しない
  - （参考）本リポジトリ `results/results_nelsi_taxa32_L500` には $v = 0.3$ の IQ-TREE 2 `WAG+G4` 固定版があるが、$D = 3.0$ なし・`GS` なし・`gap 20/2`・`MSA+NJ = wag_gamma`。

---

### 5. LBA スイープ（$\mathrm{LBA} \in \{1\times, 3\times, 5\times\}$, $N=32, L=500, v=0.6$）
- **存在するデータ**:
  - **$\mathrm{LBA} = 1\times$**: デフォルト条件と同一（4 手法が `JoiningBasedOnAdditivity` に存在、IQ-TREE 2 `MSA+ML` と `FastME (NNI+SPR)` が欠損）
- **存在しないデータ**:
  - **$\mathrm{LBA} = 3\times, 5\times$**: **全 7 手法・全距離**（本リポジトリの `results_nelsi_lbs3/5` は $N=20, v=0.3$ のため非該当）

---

## 新規データ収集用ファイル・スクリプト一覧

### 1. コピー済み既存データ（`graph/`）
- `graph/existing_joining_benchmark_results.csv`（`JoiningBasedOnAdditivity/benchmark_results.csv` のコピー）
- `graph/existing_joining_summary_by_condition.csv`（`JoiningBasedOnAdditivity/results/nelsi_v06_v10/summary_by_condition.csv` のコピー）

### 2. Nextflow 設定ファイル（`next_configs/graph_benchmark/`）
- `next_configs/graph_benchmark/base_small_medium.config`: $N \le 64$ 用デフォルト設定（$D \in [0.1..3.0]$, $N=32$, $L=500$, `indel=0.1`, `nelsi_v=0.6`, `lba_ratio=1.0`, `100 rep`, 全 8 手法有効（`PWA_LOCAL+NJ` 含む）, `BLOSUM62 open=10 extend=1`, `nj_spr=true`）
- `next_configs/graph_benchmark/large_taxa_128_256.config`: $N=128, 256$ 用設定（`chunk_size=2`、メモリ・実行時間枠を拡張）

### 3. 実行スクリプト（`run_scripts/graph_benchmark/`）
※ デフォルト点（$N=32, L=500, v=0.6, \mathrm{LBA}=1\times$）の出力先を `results/graph_benchmark/default_N32_L500_v06_lba1` に統一しているため、`run_default_N32_L500_v06.sh` を先に実行すると各スイープの `-resume` で重複計算をスキップできます。

| スクリプト名 | 対象条件 | 主な出力先 (`results/graph_benchmark/...`) |
| :--- | :--- | :--- |
| `run_scripts/graph_benchmark/run_default_N32_L500_v06.sh` | デフォルト（$N=32, L=500, v=0.6, \mathrm{LBA}=1\times$） | `default_N32_L500_v06_lba1` |
| `run_scripts/graph_benchmark/run_taxa_16_32_64.sh` | Taxa スイープ前半（$N \in \{16, 32, 64\}$） | `taxa_N16_L500_v06_lba1`, `default_...`, `taxa_N64_L500_v06_lba1` |
| `run_scripts/graph_benchmark/run_taxa_128_256.sh` | Taxa スイープ後半（$N \in \{128, 256\}$, `chunk_size=2, 1`） | `taxa_N128_L500_v06_lba1`, `taxa_N256_L500_v06_lba1` |
| `run_scripts/graph_benchmark/run_lengths_300_500_1000_1500.sh` | 配列長スイープ（$L \in \{300, 1000, 1500\}$、$L=500$ は `run_taxa_16_32_64.sh` で実行） | `length_N32_L{300,1000,1500}_v06_lba1` |
| `run_scripts/graph_benchmark/run_nelsi_v_00_03_06_10.sh` | NELSI $v$ スイープ（$v \in \{0.0, 0.3, 1.0\}$、$v=0.6$ は `run_taxa_16_32_64.sh` で実行） | `nelsi_N32_L500_v{00,03,10}_lba1` |
| `run_scripts/graph_benchmark/run_lba_1_3_5.sh` | LBA スイープ（$\mathrm{LBA} \in \{3\times, 5\times\}$、$1\times$ は `run_taxa_16_32_64.sh` で実行） | `lba_N32_L500_v06_lba{3,5}` |
| `run_scripts/graph_benchmark/run_indel_005.sh` | Indel 率変更（`insert_rate=0.05, delete_rate=0.05`、他はデフォルト: $N=32, L=500, v=0.6, \mathrm{LBA}=1\times$） | `indel_N32_L500_v06_lba1_indel005` |
| `run_scripts/graph_benchmark/run_length_200.sh` | 配列長追加（`L=200`、他はデフォルト: $N=32, v=0.6, \mathrm{LBA}=1\times$） | `length_N32_L200_v06_lba1` |
| `run_scripts/graph_benchmark/run_nelsi_v_15_20.sh` | NELSI $v$ 追加（`v=1.5, 2.0`、他はデフォルト: $N=32, L=500, \mathrm{LBA}=1\times$） | `nelsi_N32_L500_v{15,20}_lba1` |
| `run_scripts/graph_benchmark/run_ics_full_default.sh` | ICS Full（`AliSim ICS+G4`, `indel=0.10`、他はデフォルト） | `ics_full_N32_L500_v06_lba1` |
| `run_scripts/graph_benchmark/run_ics_full_indel_005.sh` | ICS Full + Indel 率変更（`AliSim ICS+G4`, `insert_rate=0.05, delete_rate=0.05`、他はデフォルト） | `ics_full_N32_L500_v06_lba1_indel005` |

### 4. パイプライン側の拡張（FastME NNI+SPR 対応）
- `bin/run_nj_nni.py`（`--spr` フラグ追加で `fastme -n B -s` を実行）
- `modules/run_nj_nni.nf`（`params.nj_spr = true` 時に `--spr` を付与）
- `main.nf`（`params.nj_spr = true` 時に出力パイプライン名を `PWA+NJ+NNI+SPR`, `MMSEQS+NJ+NNI+SPR`, `MSA+NJ+NNI+SPR` に設定）


---

## 生成済みグラフ・定量結果サマリー（`graph/plots/`）

スクリプト: [analysis/plot_graph_benchmark.py](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/analysis/plot_graph_benchmark.py)（エラーバーは **Mean $\pm$ SE**, 300 DPI）

### 1. 進化距離 ($D$) vs $nRF$（デフォルト: $N=32, L=500, v=0.6, \mathrm{LBA}=1\times$）
- **主要 3 手法**: `graph/plots/01a_distance_nrf_core3.png`
- **全 11 手法**: `graph/plots/01b_distance_nrf_all.png`

![進化距離 vs nRF（主要3手法）](./graph/plots/01a_distance_nrf_core3.png)
![進化距離 vs nRF（全11手法）](./graph/plots/01b_distance_nrf_all.png)

- **要点**: $D \le 1.0$ では `MSA+ML` (`0.068–0.103`) が最良だが、**$D = 1.5$ で逆転（Crossover）が起き、$D = 1.5 \sim 3.0$ では `PWA+NJ`（NW Global Poisson: `0.179 → 0.362`）および `MMSEQS+NJ`（SSS linear: `0.186 → 0.360`）が `MSA+ML`（`0.186 → 0.392`）を上回る**。`PWA_LOCAL+NJ`（SW Local）は $D \ge 1.0$ で急激に悪化する。

---

### 2. レプリケート別散布図（`PSA+NJ` vs `MSA`）と $D$ ごとの勝率
- **`PSA+NJ` vs `MSA+ML`**: `graph/plots/02a_scatter_pwa_vs_msaml_by_D.png`
- **`PSA+NJ` vs `MSA+NJ`**: `graph/plots/02b_scatter_pwa_vs_msanj_by_D.png`
- **勝率集計 CSV**: `graph/plots/win_rates_pwa_vs_msa_by_D.csv`

![PSA+NJ vs MSA+ML 散布図](./graph/plots/02a_scatter_pwa_vs_msaml_by_D.png)
![PSA+NJ vs MSA+NJ 散布図](./graph/plots/02b_scatter_pwa_vs_msanj_by_D.png)

| $D$ | vs `MSA+ML`: PSA勝 / 引分 / MSA勝 | 平均 nRF (`PWA` vs `MSA+ML`) | vs `MSA+NJ`: PSA勝 / 引分 / MSA勝 | 平均 nRF (`PWA` vs `MSA+NJ`) |
| :---: | :---: | :---: | :---: | :---: |
| 0.1 | 14% / 20% / 66% | 0.1348 vs 0.0907 | 14% / 44% / 42% | 0.1348 vs 0.1179 |
| 0.2 | 15% / 8% / 77% | 0.1324 vs 0.0676 | 22% / 30% / 48% | 0.1324 vs 0.1114 |
| 0.5 | 13% / 18% / 69% | 0.1152 vs 0.0676 | 21% / 32% / 47% | 0.1152 vs 0.0979 |
| 1.0 | 26% / 18% / 56% | 0.1293 vs 0.1034 | 37% / 25% / 38% | 0.1293 vs 0.1290 |
| **1.5** | **42% / 23% / 35%** | **0.1786 vs 0.1862** | **37% / 29% / 34%** | **0.1786 vs 0.1841** |
| **2.0** | **59% / 13% / 28%** | **0.2386 vs 0.2645** | **52% / 18% / 30%** | **0.2386 vs 0.2628** |
| **3.0** | **57% / 18% / 25%** | **0.3624 vs 0.3917** | **50% / 19% / 31%** | **0.3624 vs 0.3810** |

---

### 3. LBA の影響比較（$D \in \{0.5, 1.0, 1.5\}$, $N=32, L=500, v=0.6$）
- **$D=0.5$**: `graph/plots/03a_lba_D05_nrf_core3.png` / `graph/plots/03b_lba_D05_nrf_all.png`
- **$D=1.0$**: `graph/plots/03a_lba_D1_nrf_core3.png` / `graph/plots/03b_lba_D1_nrf_all.png`
- **$D=1.5$**: `graph/plots/03a_lba_D15_nrf_core3.png` / `graph/plots/03b_lba_D15_nrf_all.png`

![LBA vs nRF（D=0.5, 主要3手法）](./graph/plots/03a_lba_D05_nrf_core3.png)
![LBA vs nRF（D=1.0, 主要3手法）](./graph/plots/03a_lba_D1_nrf_core3.png)
![LBA vs nRF（D=1.5, 主要3手法）](./graph/plots/03a_lba_D15_nrf_core3.png)

- **要点** ($1\times \to 3\times \to 5\times$): $D=0.5, 1.0$ では `MSA+ML` が一貫して最良。$D=1.5$ では $1\times$ で `PWA+NJ` (`0.1786`) が `MSA+ML` (`0.1862`) を上回るが、$3\times, 5\times$ では `MSA+ML` (`0.2041, 0.2272`) の方が LBA 耐性が高く `PWA+NJ` (`0.2172, 0.2497`) を上回る。

---

### 4. NELSI $v$ の影響比較（$D \in \{0.5, 1.0, 1.5\}$, $N=32, L=500, \mathrm{LBA}=1\times$）
- **$D=0.5$**: `graph/plots/04a_nelsi_v_D05_nrf_core3.png` / `graph/plots/04b_nelsi_v_D05_nrf_all.png`
- **$D=1.0$**: `graph/plots/04a_nelsi_v_D1_nrf_core3.png` / `graph/plots/04b_nelsi_v_D1_nrf_all.png`
- **$D=1.5$**: `graph/plots/04a_nelsi_v_D15_nrf_core3.png` / `graph/plots/04b_nelsi_v_D15_nrf_all.png`

![NELSI v vs nRF（D=0.5, 主要3手法）](./graph/plots/04a_nelsi_v_D05_nrf_core3.png)
![NELSI v vs nRF（D=1.0, 主要3手法）](./graph/plots/04a_nelsi_v_D1_nrf_core3.png)
![NELSI v vs nRF（D=1.5, 主要3手法）](./graph/plots/04a_nelsi_v_D15_nrf_core3.png)

- **要点** ($v = 0.0 \to 0.3 \to 0.6 \to 1.0$): $D=0.5, 1.0$ では全 $v$ で `MSA+ML` が最良。$D=1.5$ では $v = 0.0\text{--}0.6$ で `PWA+NJ` (`0.1559, 0.1555, 0.1786`) が `MSA+ML` (`0.1776, 0.1648, 0.1862`) を上回るが、極端な速度変動 $v=1.0$ では `MSA+ML` (`0.1955`) が `PWA+NJ` (`0.2221`) より頑健。

---

### 5. 配列長 ($L$) の影響比較（$D \in \{0.5, 1.0, 1.5\}$, $N=32, v=0.6, \mathrm{LBA}=1\times$）
- **$D=0.5$**: `graph/plots/05a_length_D05_nrf_core3.png` / `graph/plots/05b_length_D05_nrf_all.png`
- **$D=1.0$**: `graph/plots/05a_length_D1_nrf_core3.png` / `graph/plots/05b_length_D1_nrf_all.png`
- **$D=1.5$**: `graph/plots/05a_length_D15_nrf_core3.png` / `graph/plots/05b_length_D15_nrf_all.png`

![配列長 vs nRF（D=0.5, 主要3手法）](./graph/plots/05a_length_D05_nrf_core3.png)
![配列長 vs nRF（D=1.0, 主要3手法）](./graph/plots/05a_length_D1_nrf_core3.png)
![配列長 vs nRF（D=1.5, 主要3手法）](./graph/plots/05a_length_D15_nrf_core3.png)

- **要点** ($L = 300 \to 500 \to 1000 \to 1500$): いずれの距離でも長鎖化に伴い全手法が単調改善。$D=1.5$ では全配列長（$L=300, 500, 1000, 1500$）を通じて `PWA+NJ` と `MSA+ML` がほぼ拮抗（`0.220 → 0.129` vs `0.221 → 0.131`）している。

---

### 6. Taxa 数 ($N$) の影響比較（$D \in \{0.5, 1.0, 1.5\}$, $L=500, v=0.6, \mathrm{LBA}=1\times$、現時点 $N \in \{16, 32, 64\}$）
- **$D=0.5$**: `graph/plots/06a_taxa_D05_nrf_core3.png` / `graph/plots/06b_taxa_D05_nrf_all.png`
- **$D=1.0$**: `graph/plots/06a_taxa_D1_nrf_core3.png` / `graph/plots/06b_taxa_D1_nrf_all.png`
- **$D=1.5$**: `graph/plots/06a_taxa_D15_nrf_core3.png` / `graph/plots/06b_taxa_D15_nrf_all.png`

![Taxa数 vs nRF（D=0.5, 主要3手法）](./graph/plots/06a_taxa_D05_nrf_core3.png)
![Taxa数 vs nRF（D=1.0, 主要3手法）](./graph/plots/06a_taxa_D1_nrf_core3.png)
![Taxa数 vs nRF（D=1.5, 主要3手法）](./graph/plots/06a_taxa_D15_nrf_core3.png)

- **要点** ($N = 16 \to 32 \to 64$): `MSA+ML` は $N$ が増えても劣化せず（$D=1.5$ では $0.1908 \to 0.1680$ とむしろ改善）、$D=1.5$ において $N=16, 32$ では `PWA+NJ` が優位だったのに対し **$N=64$ では再び `MSA+ML` が逆転**している（※ 当面 `N=128` までを対象とし、`N=128` 取得後に `plot_graph_benchmark.py` を再実行して自動反映予定）。

---

### 7. 基準条件 = 1.0 正規化プロット（相対倍率比較: $D \in \{0.5, 1.0, 1.5\}$）
各手法について、基準条件（$\mathrm{LBA}=1\times$, `v=0.0`, **`L=300`**, `N=16`）の平均 $nRF$ を **1.0** として正規化したプロット（`*_norm_{core3,all}.png`, 計 24 枚）を作成しました（$y > 1.0$ で基準比で悪化、$y < 1.0$ で改善）。

- **LBA ($\mathrm{LBA}=1\times$ を 1.0)**: `graph/plots/03{c,d}_lba_{D05,D1,D15}_nrf_norm_{core3,all}.png`
- **NELSI $v$ ($v=0.0$ を 1.0)**: `graph/plots/04{c,d}_nelsi_v_{D05,D1,D15}_nrf_norm_{core3,all}.png`
- **配列長 ($L=300$ を 1.0)**: `graph/plots/05{c,d}_length_{D05,D1,D15}_nrf_norm_{core3,all}.png`
- **Taxa 数 ($N=16$ を 1.0)**: `graph/plots/06{c,d}_taxa_{D05,D1,D15}_nrf_norm_{core3,all}.png`

![LBA 相対倍率（D=1.0, 主要3手法）](./graph/plots/03c_lba_D1_nrf_norm_core3.png)
![NELSI v 相対倍率（D=1.0, 主要3手法）](./graph/plots/04c_nelsi_v_D1_nrf_norm_core3.png)
![配列長 相対倍率（D=1.0, 主要3手法）](./graph/plots/05c_length_D1_nrf_norm_core3.png)
![Taxa数 相対倍率（D=1.0, 主要3手法）](./graph/plots/06c_taxa_D1_nrf_norm_core3.png)

---

## 8. 追加検証グラフ（MSA精度・逆転メカニズム・距離行列特性・LBA引き寄せ）

追加解析スクリプト: [analysis/plot_graph_deep_dive.py](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/analysis/plot_graph_deep_dive.py)（300 DPI, Mean $\pm$ SE）

### 8-1. 進化距離に対する MSA 精度（SP score 等）の推移
- **図**: `graph/plots/07_msa_accuracy_vs_distance.png`

![MSA精度と進化距離の関係](./graph/plots/07_msa_accuracy_vs_distance.png)

| $D$ | `sp_score` | `modeler_score` | `msa_length_ratio` | `true_gap_ratio` | `est_gap_ratio` | `sss_mean` | `gamma_alpha` (`MFP`) | `WAG+G4` 選択率 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.1 | 0.9937 | 0.9919 | 0.9829 | 0.2945 | 0.2825 | 0.7625 | 1.0564 | 89% |
| 0.2 | 0.9818 | 0.9748 | 0.9441 | 0.4498 | 0.4177 | 0.5883 | 1.1926 | 100% |
| 0.5 | 0.8968 | 0.8586 | 0.7983 | 0.6779 | 0.5981 | 0.2745 | 1.4799 | 96% |
| 1.0 | 0.6720 | 0.5795 | 0.5796 | 0.8064 | 0.6674 | 0.1048 | 2.1391 | 75% |
| **1.5** | **0.4628** | **0.3491** | **0.4329** | **0.8616** | **0.6807** | **0.0599** | **2.9524** | **54%** |
| 2.0 | 0.3474 | 0.2193 | 0.3419 | 0.8925 | 0.6855 | 0.0411 | 3.5575 | 38% |
| 3.0 | 0.2765 | 0.1258 | 0.2495 | 0.9243 | 0.6960 | 0.0258 | 3.8852 | 13% |

### 8-2. `sp_score` が駆動する逆転（Crossover）とモデル推定の影響切り分け
- **図**: `graph/plots/08_sp_score_drives_crossover.png`

![SPスコアによる逆転とモデル推定 vs WAG+G4](./graph/plots/08_sp_score_drives_crossover.png)

### 8-3. NJ 各手法の距離行列品質（真の樹上距離との相関・飽和バイアス）
- **図**: `graph/plots/09_distance_matrix_quality_vs_D.png`

![距離行列の相関とバイアス](./graph/plots/09_distance_matrix_quality_vs_D.png)

### 8-4. LBA 引き寄せバイアス（$\Delta d_s$）と主要 7 手法ファミリーの比較
- **図**: `graph/plots/10_lba_ds_bias_and_model_comparison.png`

![LBA引き寄せと7手法ファミリー比較](./graph/plots/10_lba_ds_bias_and_model_comparison.png)

---

## 9. 総合考察とさらに調べるべき項目

### 9-1. 全実験結果からの総合考察（5つの核心的知見）

1. **MAFFT のオーバーアライメント（過圧縮）による MSA 崩壊が $D \approx 1.5$ での逆転の直接原因である**
   - `D = 0.1 → 3.0` にかけて、真の MSA には挿入欠失の蓄積により大量のギャップ（`true_gap_ratio = 0.295 → 0.924`）が含まれる一方、MAFFT の推定 MSA は `est_gap_ratio ≈ 0.68–0.70` で頭打ちとなり、`msa_length_ratio`（推定長/真長）が `0.983 → 0.433 (D=1.5) → 0.250 (D=3.0)` まで極端に短く潰れる（**オーバーアライメント**）。
   - その結果、本来別サイトである非相同残基が同じ列に詰め込まれ、**`sp_score` が `0.994 (D=0.1) → 0.672 (D=1.0) → 0.463 (D=1.5) → 0.277 (D=3.0)` へと急落**する。
   - レプリケート単位で `sp_score` と $\Delta nRF = nRF(\mathrm{PWA+NJ}) - nRF(\mathrm{MSA+ML})$ を比較すると（図 08-A）、**`sp_score ≲ 0.50`（`sss_mean ≲ 0.06`）を境に平均 $\Delta nRF$ が負へ転じ、グローバル `PWA+NJ`（および `MMSEQS+NJ`）が `MSA+ML` を逆転**する（勝率でも $D=1.5$ で 42% vs 35%、$D=2.0$ で 59% vs 28%）。

2. **高距離域での `MSA+ML` 劣化は「モデル推定（`MFP`）の失敗」ではなく「アライメント誤差」に起因する**
   - 非相同残基が同一列に詰め込まれると、本来遅いサイトと速いサイトの区別（速度不均一性）が潰れて見かけ上どの列も一様に高変異に見え、IQ-TREE が推定する離散 Gamma 形状母数 **`gamma_alpha` が真値 `1.0` から `2.95 (D=1.5) → 3.89 (D=3.0)` へ大きく膨張**する。同時に BIC での正解モデル `WAG+G4` 選択率も `100% (D=0.2) → 54% (D=1.5) → 13% (D=3.0)` へ低下する（`D=3.0` では `WAG+R3` 46%、`WAG+I+G4` 22% に分散）。
   - しかし、**真の生成モデル `WAG+G4` を固定した `MSA+ML_WAG_G4` と `MSA+ML (MFP)` の $nRF$ 差は全距離で `0.002` 未満**（$D=3.0$ で `0.3897` vs `0.3917`）であり、**モデルを当て直しても精度は改善しない**。つまり高距離域における ML 劣化の支配的要因は 100% MSA のアライメント崩壊にある。

3. **「距離相関は `MSA+NJ` > `PWA+NJ` なのに木精度は `PWA+NJ` が勝つ」逆説と、同じ局所整列でも `PWA_LOCAL+NJ` が崩壊し `MMSEQS+NJ` が残る理由**
   - $D \ge 1.5$ において真の樹上距離との相関係数 `dist_corr` 自体は `MSA+NJ`（`0.894 → 0.651`）の方が `PWA+NJ`（`0.846 → 0.585`）より高いにもかかわらず、木トポロジー誤差 $nRF$ では `PWA+NJ`（`0.239`, `0.362`）が `MSA+NJ`（`0.263`, `0.381`）を上回る（図 09）。
   - これは、`MSA` が単一のガイドツリーに沿って整列を行うため、**ガイドツリーの間違いに沿った「系統的（木構造的に相関した）アライメント誤差」**が全ペアに共通注入され、NJ でもそのまま偽の分岐として固定されるのに対し、ペア独立の `PWA+NJ` では誤差がペア間で非相関であり、NJ の 4 点平均化によって部分的に相殺されるためと考えられる。
   - 一方、同じペアワイズでも **`PWA_LOCAL+NJ`（Smith-Waterman 局所整列＋不一致率 $p$ からの Poisson 距離）は $D \ge 1.0$ で壊滅的に崩壊**する（$D=3.0$ で `dist_corr = 0.315`, `nRF = 0.640`）。SW 局所整列は遠縁配列ペアから「最もよく一致した短い局所断片（高一致率の偶然マッチ領域）」だけを切り出すため、真の遠距離を極端に過小評価する。同じ局所整列ベースでも `MMSEQS+NJ`（`SSS linear`: 自己スコア和 $S(i,i)+S(j,j)$ で全長正規化）は配列長・非整列領域のペナルティを自然に反映するため崩壊せず（$D=3.0$ で `nRF = 0.360`）、全距離法中で最高水準を維持する。

4. **配列長 $L$ と Taxa 数 $N$ が精度に効くメカニズムの本質的違い**
   - **配列長 $L$（300 → 1500）**: 図 07-B の通り、配列長を 5 倍にしても **`sp_score` 自体は全く改善しない**（$D=1.5$ で `0.474 → 0.455`）。それでも $nRF$ が約半分（`0.151 → 0.058` at $D=1.0$）まで下がるのは、サイト数の増加により推定量の**統計的分散が $1/\sqrt{L}$ オーダーで減少する**ためである。
   - **Taxa 数 $N$（16 → 64）**: $D \le 1.0$ では配列数が増えるほど配列空間を橋渡しする中間配列（stepping stone）が増え、`sp_score` が向上する（$D=1.0$ で `0.658 → 0.690`）。これが `MSA+ML` のみに強い追い風となり、$D=1.5$ では $N=16, 32$ で `PWA+NJ` に負けていた `MSA+ML` が **$N=64$ で再逆転（`0.168` vs `0.185`）**する。逆に $D=3.0$ では中間配列の効果よりもプロファイル整列の誤差蓄積が上回り、`sp_score` が `0.332 (N=16) → 0.235 (N=64)` へ低下している。

5. **LBA および強速度変動（`nelsi_v = 1.0`）に対する `MSA+ML` の構造的優位性**
   - 通常条件の $D=1.5$ では `PWA+NJ` が `MSA+ML` を上回るが、`LBA = 3x, 5x` や `nelsi_v = 1.0` では再び `MSA+ML` が最良となる。図 10-A に示す通り、LBA 強度を上げると距離法（`PWA+NJ`, `MMSEQS+NJ`, `GS`, `MSA+NJ`）では長枝ペア間のノード距離が真の木より大幅に近づく強い**長枝引き寄せバイアス**（$\Delta d_s = -0.43 \sim -0.81$）が発生するのに対し、`MSA+ML` は枝ごとの置換確率モデルにより $\Delta d_s$ を `-0.09 ~ -0.20` に抑え込めるためである。

---

### 9-2. さらに調べるべき項目（優先度順）

1. **【最優先・技術課題】FastME (`NNI+SPR`) が元の NJ と完全一致していた原因（`-q` オプション）の検証と再評価**
   - 今回のデータ（11 条件 × 7,700 ペア）を精査したところ、**`PWA+NJ`・`MSA+NJ` は 7,700 件すべてで `+NNI+SPR` と $nRF$ が完全一致**（`MMSEQS+NJ` も 7,700 件中 7,699 件が一致）していた。
   - 原因を切り分け検証した結果、[bin/run_nj_nni.py](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/bin/run_nj_nni.py#L147-L154) が FastME に渡している **`-q` オプション（三角不等式違反時に非対角要素全体へ大きな正の定数を加算して距離行列を star-like に補正する処理）** が原因と判明した。`results_nelsi_ics_full_v06` の $D=2.0$（20 反復）で検証したところ、`-q` 有りでは 10/10 件でトポロジー変化 0 件だったのに対し、**`-q` を外して `-nB -s` で実行するとトポロジー改善が発生し、平均 $nRF$ が `0.2147 → 0.2000` に向上**することを確認した。スパコン上に保存済みの `.phylip` 行列に対して `-q` なし版 `FastME (NNI+SPR)` を再評価する価値が高い。

2. **大規模 Taxa 数（$N = 128, 256$）における精度推移の確認**
   - まだ未取得の $N=128, 256$（[run_taxa_128_256.sh](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/run_scripts/graph_benchmark/run_taxa_128_256.sh)）を取得し、$D=1.0\text{--}1.5$ で見られた「中間配列による `MSA+ML` 改善」が $N=128, 256$ でも維持されるのか、あるいは $D=3.0$ のように `sp_score` 低下から崩壊に転じるのかを検証する。

3. **高精度反復改善型 MSA（`MAFFT L-INS-i`）および `TRUE_MSA+ML` によるアラインメント寄与の切り分け**
   - `--auto` モードの MAFFT ではなく局所ペア情報を活用する `MAFFT L-INS-i`（`--localpair --maxiterate 1000`）および `TRUE_MSA+ML` を同一条件（少なくとも $N=32, L=500$）で比較し、$D \ge 1.5$ の逆転がガイドツリー依存の誤差によるものか、アミノ酸配列自体のホモロジー情報限界によるものかを分離する。

4. **高距離域（$D = 2.0, 3.0$）における LBA × NELSI $v$ 交差条件と枝長歪み（KF-BSD / $R_{\text{ext}}$）の解析**
   - 今回は $D=0.5, 1.0, 1.5$ を中心に LBA・$v$ の影響を見たが、完全に MSA が崩壊した $D=2.0, 3.0$ 領域で LBA・速度変動が加わった場合の逆転境界の変化、および `rep1` サンプルを用いた枝長分布（`KF-BSD` や末端枝比 $R_{\text{ext}}$）を定量化する。

---

## 8. 追加解析グラフ（MSA精度・逆転メカニズム・距離行列特性・LBA引き寄せ）

追加解析スクリプト: [analysis/plot_graph_deep_dive.py](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/analysis/plot_graph_deep_dive.py)

1. **進化距離 ($D$) に伴う MSA 精度の劣化と各スイープへの感度**: `./graph/plots/07_msa_accuracy_vs_distance.png`
2. **SP スコアによる PSA vs MSA 逆転の駆動と Gamma $\alpha$ 歪み**: `./graph/plots/08_sp_score_drives_crossover.png`
3. **各 NJ 距離行列の真の樹上距離との相関 (`dist_corr`)・飽和バイアス (`dist_bias`)**: `./graph/plots/09_distance_matrix_quality_vs_D.png`
4. **LBA における長枝引き寄せバイアス ($\Delta d_s$) と主要 7 手法群の全体比較**: `./graph/plots/10_lba_ds_bias_and_model_comparison.png`

![MSA精度・ギャップ圧縮・スイープ感度](./graph/plots/07_msa_accuracy_vs_distance.png)
![SPスコアによる逆転とGamma alpha歪み](./graph/plots/08_sp_score_drives_crossover.png)
![距離行列の相関と飽和バイアス](./graph/plots/09_distance_matrix_quality_vs_D.png)
![LBA引き寄せバイアスと7手法群比較](./graph/plots/10_lba_ds_bias_and_model_comparison.png)

### 進化距離 $D$ 別の MSA 精度・配列類似度・モデル推定パラメータ（デフォルト条件: $N=32, L=500, v=0.6, \mathrm{LBA}=1\times$）

| $D$ | `sp_score` | `modeler_score` | `msa_length_ratio` (Est/True) | `true_gap_ratio` | `est_gap_ratio` | `sss_mean` | `gamma_alpha` (MFP) | `WAG+G4` 選択率 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.1 | 0.9937 | 0.9919 | 0.9829 | 0.2945 | 0.2825 | 0.7625 | 1.0564 | 89% |
| 0.2 | 0.9818 | 0.9748 | 0.9441 | 0.4498 | 0.4177 | 0.5883 | 1.1926 | 100% |
| 0.5 | 0.8968 | 0.8586 | 0.7983 | 0.6779 | 0.5981 | 0.2745 | 1.4799 | 96% |
| 1.0 | 0.6720 | 0.5795 | 0.5796 | 0.8064 | 0.6674 | 0.1048 | 2.1391 | 75% |
| **1.5** | **0.4628** | **0.3491** | **0.4329** | **0.8616** | **0.6807** | **0.0599** | **2.9524** | **54%** |
| 2.0 | 0.3474 | 0.2193 | 0.3419 | 0.8925 | 0.6855 | 0.0411 | 3.5575 | 38% |
| 3.0 | 0.2765 | 0.1258 | 0.2495 | 0.9243 | 0.6960 | 0.0258 | 3.8852 | 13% |

---

## 9. 総合考察とさらに調べるべき項目

### 総合考察（5つの核心的知見）

1. **MSA 崩壊（ギャップ過圧縮・オーバーアライメント）が $D \approx 1.5$ での PSA vs MSA 逆転を引き起こす**
   - 進化距離 $D$ が大きくなるにつれて、真の MSA 長はインデル蓄積により拡大し `true_gap_ratio` は `0.2945`（$D=0.1$）→ `0.8616`（$D=1.5$）→ `0.9243`（$D=3.0$）へ達します。一方、MAFFT の推定 MSA はギャップを挿入しきれず、`est_gap_ratio` が約 `0.68–0.70` で頭打ちとなり、`msa_length_ratio`（推定長/真長）が `0.983` → `0.433`（$D=1.5$）→ `0.250`（$D=3.0$）へと極端に圧縮されます。
   - その結果、`sp_score` は `0.994` → `0.672`（$D=1.0$）→ `0.463`（$D=1.5$）→ `0.277`（$D=3.0$）へ急落し、非相同残基が同一列に誤整列されます。レプリケート別の $\Delta nRF = nRF(\text{PWA+NJ}) - nRF(\text{MSA+ML})$ を `sp_score` に対してプロットすると（図 8A）、**`sp_score ≈ 0.50`（`sss_mean ≈ 0.06`）を境に優劣が逆転**し、それ以下では `PWA+NJ`（NW Global）および `MMSEQS+NJ`（SSS linear）が `MSA+ML` を安定して上回ります。

2. **高距離での `MSA+ML` 劣化原因は「モデル推定の失敗」ではなく「100% アライメント崩壊」**
   - 図 8B の通り、アライメントの過圧縮が進むと多くの列がランダムなアミノ酸置換列に見えるため、見かけのサイト間速度が均一化し、IQ-TREE (`MFP`) が推定する Gamma 形状パラメータ `gamma_alpha` は真値 `1.0` から `2.95`（$D=1.5$）→ `3.89`（$D=3.0$）へ大きく膨張します。これに伴い `WAG+G4` の BIC 選択率も `100%`（$D=0.2$）→ `54%`（$D=1.5$）→ `13%`（$D=3.0$）へ低下し、`WAG+R3` 等が選ばれるようになります。
   - しかし、真の置換モデルを固定した `MSA+ML_WAG_G4` と `MSA+ML (MFP)` を比較すると、$nRF$ の差は全距離帯で **$< 0.002$**（$D=3.0$ で `0.3897` vs `0.3917`）とほぼ完全に一致しています。すなわち、**正しい置換モデルを与えてもアライメントが壊れた状態では ML 精度は回復しない**ことが実証されました。

3. **「距離相関 `dist_corr` は `MSA+NJ` > `PWA+NJ` なのに、`nRF` では `PWA+NJ` が勝つ」逆説と `PWA_LOCAL+NJ` 崩壊の理由**
   - 図 9A の通り、真の樹上距離との相関係数 `dist_corr` 自体は $D \ge 1.5$ でも `MSA+NJ`（`0.894 → 0.651`）の方が `PWA+NJ`（`0.846 → 0.585`）より高く維持されています。にもかかわらず木トポロジー誤差 $nRF$ では `PWA+NJ`（$D=2.0$: `0.2386`, $D=3.0$: `0.3624`）が `MSA+NJ`（`0.2628`, `0.3810`）を上回ります。
   - この理由は、MSA では MAFFT のガイドツリーに沿って配列が引き寄せられるため**全ペアに相関した系統的（木構造を持った）アライメント誤差**が注入されるのに対し、ペアワイズ独立に整列する `PWA+NJ` では誤差がペア間で無相関であり、NJ 法の 4 点平均化プロセスで相殺されやすいためと考えられます。
   - 一方、同じペアワイズ整列でも **`PWA_LOCAL+NJ`（Smith-Waterman 局所整列 + Poisson, 10/1）は $D \ge 1.0$ で急速に崩壊**します（`dist_corr`: $D=0.5$ の `0.953` → $D=1.0$ の `0.743` → $D=3.0$ の `0.315`、$nRF$ は `0.640`）。局所整列は遠縁ペアにおいて最も一致度の高い短い局所断片だけを切り出すため、無関係な残基一致による「局所的過剰適合（見かけの低距離化）」が起きるためです。同じ局所アライメントでも全長スコア（自己比較ビットスコア和）で正規化する `MMSEQS+NJ`（SSS linear）はこの破綻を回避し、距離法の中で最良水準の精度（$D=3.0$ で `0.3603`）を保ちます。

4. **配列長 $L$ と Taxa 数 $N$ で改善・悪化のメカニズムが異なる**
   - **配列長 $L$（$300 \to 1500$）**: 図 7B の通り、配列長を 5 倍にしても **`sp_score` 自体は全く向上しません**（$D=1.5$ で $L=300$: `0.4737` vs $L=1500$: `0.4545`）。長鎖化による $nRF$ の大幅改善（`0.1510 → 0.0583` at $D=1.0$）は、アライメント精度の向上ではなく「独立サイトのサンプル数増加による推定分散の減少」によるものです。
   - **Taxa 数 $N$（$16 \to 64$）**: 中距離（$D=0.5, 1.0$）では配列数が増えることで中間配列（stepping stone）が補間され、`sp_score` が `0.6583`（$N=16$）→ `0.6904`（$N=64$）へとわずかに改善します。この恩恵と尤度情報の増加により、`MSA+ML` は $N=16 \to 64$ でも全く劣化せず（$D=1.5$ では `0.1908 → 0.1680` とむしろ向上）、$N=16, 32$ では `PWA+NJ` に逆転されていた $D=1.5$ でも $N=64$ で再び `MSA+ML` が逆転します。

5. **LBA（$3\times, 5\times$）および強速度不均一性（$v=1.0$）における `MSA+ML` の優位性**
   - 図 10A の通り、$D=1.5$ の逆転域であっても `LBA = 3x, 5x` の強い長枝誘引下では、距離法（`PWA+NJ`, `MMSEQS+NJ`, `GS`）に強い長枝引き寄せバイアス（$\Delta d_s = d_s(\text{Est}) - d_s(\text{True}) \approx -0.54 \sim -0.81$）が発生し、長枝同士が誤って近接配置されやすくなります。これに対し `MSA+ML` は枝ごとの置換確率モデルにより $\Delta d_s$ を `-0.09 ~ -0.20` に抑えるため、LBA が強い条件や枝間速度変動が大きい条件（`v = 1.0`）では `PWA+NJ` より高い頑健性を維持します。

---

### さらに調べるべき項目（優先度順）

1. **【最優先・技術課題】FastME (`NNI+SPR`) が元の `NJ` と一致していた原因（`-q` オプション等）の修正と再評価**
   - 全 11 条件・7,700 ペアの集計において、`PWA+NJ+NNI+SPR` と `MSA+NJ+NNI+SPR` は **7,700 件中 7,700 件（100%）**、`MMSEQS+NJ+NNI+SPR` も **7,700 件中 7,699 件** で元の `NJ` と $nRF$ が完全一致していました。
   - 原因を切り分け検証した結果、[bin/run_nj_nni.py](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/bin/run_nj_nni.py) がデフォルトで付与している FastME の **`-q`（三角不等式違反の自動補正）** が距離行列の非対角成分を一律底上げして木を平準化すること、および `-n B` の引数渡しにより、実質的に NNI/SPR によるトポロジー更新が止まっていたことが判明しました。実際に `D=2.0` のデータ（20 木）で `-q` を外して `fastme -nB -s` を実行したところ、元の `NJ`（`nRF = 0.2147`）から **`nRF = 0.2000`** へ明確に改善することを確認しました。
   - **次のアクション**: `bin/run_nj_nni.py` の `-q` 扱い・`-nB` 指定を修正した上で、保存済み `.phylip` 行列に対して FastME (`NNI+SPR`) および `AddNJ` 系を再評価し、「距離行列が悪いのではなく NJ の最適化不足なのか」を切り分ける必要があります。

2. **大規模 Taxa 数（$N = 128, 256$）での「中間配列効果 vs プロファイル誤差蓄積」の決着**
   - 図 7B において $D=3.0$ の極限距離ではすでに $N=16$（`sp_score = 0.3316`）→ $N=64$（`0.2351`）と MSA 精度の低下が始まっています。現在未取得の **`N = 128, 256`**（[run_taxa_128_256.sh](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/run_scripts/graph_benchmark/run_taxa_128_256.sh)）を取得し、Taxa 数増加によって `MSA+ML` の優位性が維持されるか、あるいは大規模 MSA の崩壊で `PSA+NJ` / `MMSEQS+NJ` に再逆転されるかを検証すべきです。

3. **反復改善型高精度アライナー（`MAFFT L-INS-i`）と `TRUE_MSA+ML` による「ガイドツリー誤差」の分離**
   - 今回の `MAFFT --auto` は配列数・データサイズに応じて高速なプログレッシブ法に切り替わるため、$D \ge 1.5$ での逆転が「ガイドツリー依存のアラインメント誤差」によるものか、配列自体の情報限界によるものかを切り分けるため、代表的な $D=1.0, 1.5, 2.0$ で `L-INS-i` および `TRUE_MSA+ML` を比較することが有益です。

4. **高距離域（$D=2.0, 3.0$）における LBA × NELSI $v$ 交差条件と枝長再現性（`KF-BSD` / $R_{\text{ext}}$）**
   - 今回の LBA・$v$・$L$・$N$ 比較グラフは主に $D \in \{0.5, 1.0, 1.5\}$ で評価しましたが、すでに `all_graph_benchmark_results.csv` には $D=2.0, 3.0$ も含まれています。MSA が大きく崩れる $D=2.0, 3.0$ 下で LBA や $v$ が `MSA+ML` vs `PSA+NJ` の勝敗をどう変えるか、また推定された系統樹（`rep1` サンプル等）の枝長歪みの比較も追加解析として有望です。

---

## 8. 追加解析グラフ（MSA精度・逆転メカニズム・距離行列特性・LBA引き寄せ）

スクリプト: [analysis/plot_graph_deep_dive.py](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/analysis/plot_graph_deep_dive.py)（Mean $\pm$ SE, 300 DPI）

![MSA精度とスイープ感度](./graph/plots/07_msa_accuracy_vs_distance.png)
![SPスコアと逆転メカニズム](./graph/plots/08_sp_score_drives_crossover.png)
![距離行列の相関とバイアス](./graph/plots/09_distance_matrix_quality_vs_D.png)
![LBA引き寄せバイアスと7手法比較](./graph/plots/10_lba_ds_bias_and_model_comparison.png)

### デフォルト条件（$N=32, L=500, v=0.6, \mathrm{LBA}=1\times$）におけるアライメント精度・モデル推定の推移

| $D$ | `sp_score` | `modeler_score` | `msa_length_ratio` | `true_gap_ratio` | `est_gap_ratio` | `sss_mean` | `gamma_alpha` | `WAG+G4` 選択率 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.1 | 0.9937 | 0.9919 | 0.9829 | 0.2945 | 0.2825 | 0.7625 | 1.0564 | 89% |
| 0.2 | 0.9818 | 0.9748 | 0.9441 | 0.4498 | 0.4177 | 0.5883 | 1.1926 | 100% |
| 0.5 | 0.8968 | 0.8586 | 0.7983 | 0.6779 | 0.5981 | 0.2745 | 1.4799 | 96% |
| 1.0 | 0.6720 | 0.5795 | 0.5796 | 0.8064 | 0.6674 | 0.1048 | 2.1391 | 75% |
| **1.5** | **0.4628** | **0.3491** | **0.4329** | **0.8616** | **0.6807** | **0.0599** | **2.9524** | **54%** |
| 2.0 | 0.3474 | 0.2193 | 0.3419 | 0.8925 | 0.6855 | 0.0411 | 3.5575 | 38% |
| 3.0 | 0.2765 | 0.1258 | 0.2495 | 0.9243 | 0.6960 | 0.0258 | 3.8852 | 13% |

---

## 9. 総合考察とさらに調べるべき項目

### 総合考察（5つの核心的知見）

1. **MSA 崩壊（ギャップ過圧縮・オーバーアライメント）が $D=1.5$ での逆転（Crossover）を直接駆動している**
   - $D=0.1 \to 1.5 \to 3.0$ にかけて `sp_score` は `0.994 → 0.463 → 0.277` へ急落し、同時に `msa_length_ratio`（推定長 / 真の MSA 長）が `0.983 → 0.433 → 0.250` へと大幅に縮む（真のギャップ率 `0.924` に対し推定は `0.696` で頭打ち）。
   - 非相同残基を無理に同一列へ詰め込むオーバーアライメントにより、**`sp_score ≲ 0.50`（`sss_mean ≲ 0.06`）を下回ると `PWA+NJ` / `MMSEQS+NJ` が `MSA+ML` を逆転**する（$D=1.5$: `0.1786` vs `0.1862`、$D=2.0$: `0.2386` vs `0.2645`）。

2. **高距離域における ML 劣化の原因は「モデル選択の失敗」ではなく「100% アライメント誤差」**
   - 非相同残基が同一列に混入すると全サイトが見かけ上均一に高速置換しているように見えるため、IQ-TREE の推定 `gamma_alpha` が真値 `1.0` から `3.89`（$D=3.0$）まで膨張し、真のモデル `WAG+G4` の BIC 選択率も `100% (D=0.2) → 13% (D=3.0)` へ低下する。
   - しかし `MSA+ML (MFP)` と真モデル固定 `MSA+ML_WAG_G4` の $nRF$ 差は全距離で `< 0.002`（$D=3.0$ で `0.3917` vs `0.3897`）であり、モデルを指定しても精度は改善しない。

3. **「距離相関 `dist_corr` は `MSA+NJ` > `PWA+NJ` なのに、`nRF` は `PWA+NJ` が勝つ」逆説と `PWA_LOCAL+NJ` 崩壊**
   - $D \ge 1.5$ では真の樹上距離との相関係数 `dist_corr` は `MSA+NJ`（$D=2.0$ で `0.813`）の方が `PWA+NJ`（`0.751`）より高いにもかかわらず、トポロジー精度 $nRF$ は `PWA+NJ`（`0.239`）が `MSA+NJ`（`0.263`）を上回る。MAFFT はガイドツリーに沿って全ペアへ**系統的（相関のある）アライメント誤差**を注入するのに対し、`PWA+NJ` は各ペアを独立に整列するため誤差が非系統的で NJ の平均化により相殺されやすい。
   - 一方、同じ PSA でも `PWA_LOCAL+NJ`（SW Local, `10/1`）は $D \ge 1.0$ で 10〜20 残基の局所偶然一致のみを切り出して距離を過小評価するため `dist_corr` が `0.315`（$D=3.0$）まで崩壊する（局所整列でも全長スコアで正規化する `MMSEQS+NJ` SSS linear は崩壊せず最良の距離法となる）。

4. **配列長 $L$ と Taxa 数 $N$ のスケーリング機構の違い**
   - `L=300 → 1500` に増やしても **`sp_score` 自体は全く向上しない**（$D=1.5$ で `0.474 → 0.455`）が、有効サイト数が 5 倍になり推定分散が下がることで全手法の $nRF$ が単調改善する。
   - 一方、`N=16 → 64` では中距離（$D=0.5, 1.0$）で中間配列（stepping stone）が増えて `sp_score` が `0.658 → 0.690` に微増し、`MSA+ML` が $D=1.5$ で再逆転（`0.191 → 0.168`）する要因となる（ただし $D=3.0$ では `0.332 → 0.235` へ低下）。

5. **LBA・強速度変動（`nelsi_v = 1.0`）では `MSA+ML` が頑健**
   - $D=1.5$ の逆転域でも、`LBA = 3x, 5x` や `v = 1.0` では距離法に強い長枝引き寄せ（$\Delta d_s = -0.54 \sim -0.81$）が生じる一方、`MSA+ML` は確率モデルにより $\Delta d_s$ を `-0.09 ~ -0.20` に抑え込み再び優位に立つ。

### さらに調べるべき項目

1. **【最優先】FastME (`NNI+SPR`) の `-q` オプション除去による再評価**
   - 現データでは `PWA+NJ` / `MSA+NJ` とも 7,700 ペア中 7,700 件すべてで `+NNI+SPR` と完全一致していた。検証の結果、[bin/run_nj_nni.py](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/bin/run_nj_nni.py#L147-L154) で渡している `-q`（三角不等式補正：違反時に全非対角距離へ大きな定数を加算）が原因で、NNI/SPR の探索改善が凍結していたことが判明した（`-q` なしでは $D=2.0$ サンプルで `nRF: 0.2147 → 0.2000` へ改善）。
2. **大規模 Taxa 数（$N = 128, 256$）での「中間配列効果 vs 誤差蓄積」の決着**（未取得 2 条件の完了待ち）。
3. **`MAFFT L-INS-i` および `TRUE_MSA+ML` による `MAFFT --auto` ガイドツリー依存性の切り分け**。
4. **高距離域（$D = 2.0, 3.0$）での LBA × `nelsi_v` 交差条件と枝長歪み（KF-BSD / $R_{\text{ext}}$）の定量化**。

---

## 10. 発表スライド用グラフ作成ルール・対象図一覧（2026-12-04 更新）

今後スライド用に作成・修正するグラフは、以下の統一フォーマットに準拠します。

### 共通フォーマットルール（`--slide` モード）

- **フォント**:
  - 通常テキスト: `Segoe UI`（PowerPoint 同梱 `.woff` を `~/.cache/phylotree_fonts/Segoe_UI_Regular.ttf` に変換して読み込み）
  - 数式・変数記号（$D, N, L, v, \Delta$ 等）: `Cambria Math`（PowerPoint 同梱 `Cambria.ttc` / `Cambriai.ttf` を `~/.cache/phylotree_fonts/` に抽出して使用し、`Cambria Math` 斜体グリフ `𝐷, 𝑁, 𝐿, 𝑣, 𝛥` 等で描画）
- **文字色**: `#282828`（タイトル・軸ラベル・目盛・枠線・凡例すべて）
- **フォントサイズ**:
  - タイトル: 原則 **非表示**（例外的に付ける場合は `30pt`）
  - 軸ラベル: `24pt`
  - 軸目盛数字（およびカラーバー目盛）: `18pt`
  - 凡例: `20pt`
- **配色パレット（上から順に使用、10 色以上必要な全手法比較では既存パレットを維持）**:
  1. `#FF4B00`（鮮やかな黄みの赤）
  2. `#005AFF`（鮮やかな青）
  3. `#03AF7A`（重厚な青みの緑）
  4. `#4DC4FF`（シアン色）
  5. `#F6AA00`（鮮やかな黄みの橙）
  6. `#FFF100`（鮮やかな黄）
  7. `#000000`（漆黒の黒色）
  8. `#990099`（奥深い紫色）
  9. `#84919E`（グレー）
- **Core 3 手法（`*_nrf_core3.png`）固有ルール**:
  - マーカー・色: `PSA+NJ` = 丸 (`o`, `#FF4B00`)、`MSA+NJ` = 三角 (`^`, `#005AFF`)、`MSA+ML` = 四角 (`s`, `#03AF7A`)
  - 凡例ラベル: `(...)` 内の詳細を省略し、`PSA+NJ`, `MSA+NJ`, `MSA+ML` と `[𝛥 = ...]`（`Cambria Math`）のみ表示
  - 縦軸ラベル: `nRF (Mean ± SE)`（`Normalized RF Distance` と括弧内 `nRF` の重複を省略）
  - 進化距離横軸（`01a`）: `0.1` と `0.2` の重なり回避のため `0.2` の目盛数字ラベルのみ非表示
  - 配列長スイープ（`05a`）: `06a`（Taxa）と並べて表示するため凡例位置を左下（`lower left`）に固定

### 発表スライド用グラフの位置と内容

| 対象 | スクリプト・実行コマンド | 出力ファイル位置 | 内容・備考 |
| :--- | :--- | :--- | :--- |
| **主要 3 手法スイープ図（13 枚）** | [analysis/plot_graph_benchmark.py](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/analysis/plot_graph_benchmark.py)<br>`micromamba run -n phylomethod_env python analysis/plot_graph_benchmark.py --slide --only-nrf-core3` | `graph/plots/`<br>- `01a_distance_nrf_core3.png`<br>- `03a_lba_{D05,D1,D15}_nrf_core3.png`<br>- `04a_nelsi_v_{D05,D1,D15}_nrf_core3.png`<br>- `05a_length_{D05,D1,D15}_nrf_core3.png`<br>- `06a_taxa_{D05,D1,D15}_nrf_core3.png` | 進化距離 $D$・LBA・NELSI $v$・配列長 $L$・Taxa 数 $N$ に対する `PSA+NJ`, `MSA+NJ`, `MSA+ML` の nRF 推移比較（タイトルなし・24pt/18pt/20pt） |
| **厳密時計 vs 自己相関緩和時計 系統樹比較図** | [plot_nelsi_variance_trees.py](file:///Users/aibarakazuki/JoiningBasedOnAdditivity/analysis/plot_nelsi_variance_trees.py)<br>`PYTHONPATH=. micromamba run -n phylomethod_env python analysis/plot_nelsi_variance_trees.py --slide` | `/Users/aibarakazuki/JoiningBasedOnAdditivity/results/nelsi_rate_trees/`<br>- `nelsi_ultrametric_vs_autocor_N32_v0.6.png`（横並び結合図）<br>（個別図 `nelsi_ultrametric_N32.png`, `nelsi_autocor_rate_N32_v0.6.png` も出力） | 例外的に 30pt タイトルあり（左: `Strict Molecular Clock (𝑣 = 0)`、右: `Autocorrelated Clock (𝑣 = 0.6)`）。左右の横軸スケールを完全一致させ、左図は `D > 1.0` を削除（`xlim=(-0.16, 1.15)`）・点線なし。右図は `Mean 𝐷 = 1.0` 点線（20pt 凡例）・枝速度カラーバー `1/3x 〜 3x`（18pt/20pt）。各葉の距離数値は非表示。 |
| **実データ 4 種 TCSur 比較図（4 枚）** | [graph/plot_real_data_tcsur.py](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/graph/plot_real_data_tcsur.py)<br>`micromamba run -n phylomethod_env python graph/plot_real_data_tcsur.py` | `graph/plots/`<br>- `real_eukaryotes_ncbi_tcsur.png`<br>- `real_bacteria_gtdb_tcsur.png`<br>- `real_amniote_ncbi_tcsur.png`<br>- `real_actinomycetota_gtdb_tcsur.png`<br>- `real_4datasets_tcsur_2x2.png`（2×2 結合図: 上段 `euk/bac`, 下段 `amn/act`） | `Eukaryotes (NCBI)`, `Bacteria (GTDB)`, `Amniote (NCBI)`, `Actinomycetota (GTDB)` の 4 手法（`MSA+ML`, `MSA+NJ`, `PSA+NJ`, `GS`）比較。30pt タイトル、縦軸 `TCSur (Mean ± SD)`（24pt）、18pt 目盛、点上平均値ラベルあり、`Best` 装飾なし、`GS` は `#4DC4FF`・`X` マーカー。 |
| **AmpliPhy E-value スイープ TCSur 比較図（2 枚）** | [graph/plot_evalue_tcsur.py](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/graph/plot_evalue_tcsur.py)<br>`micromamba run -n phylomethod_env python graph/plot_evalue_tcsur.py` | `graph/plots/`<br>- `evalue_eukaryotes_ncbi_tcsur.png`<br>- `evalue_bacteria_gtdb_tcsur.png` | 左端に `Original`（配列追加なし）、右側に E-value（$10^{-100} \sim 10^0$）別の `TCSur (Mean ± SE)` 推移（`maxa_off_keep_on` / `psa_nw10`）。4 手法（`MSA+ML`, `MSA+NJ`, `PSA+NJ`, `GS`）、30pt タイトル、24pt/18pt、下部 1 行 4 列凡例（20pt）。 |
| **MaxAlign あり・なし比較図（2 枚）** | [graph/plot_maxalign_tcsur.py](file:///Users/aibarakazuki/PhyloTree_Methods_Comparison/graph/plot_maxalign_tcsur.py)<br>`micromamba run -n phylomethod_env python graph/plot_maxalign_tcsur.py` | `graph/plots/`<br>- `maxalign_eukaryotes_ncbi_tcsur.png`<br>- `maxalign_bacteria_gtdb_tcsur.png` | `MSA+ML`（`#03AF7A`）と `MSA+NJ`（`#005AFF`）でそれぞれ MaxAlign なし（点線 `:`）と MaxAlign あり（実線 `-`, `denovo_maxa_on`）の E-value 別比較（`Original` は線なし単独プロット、Bacteria は GTDB R232 版を使用）。 |

