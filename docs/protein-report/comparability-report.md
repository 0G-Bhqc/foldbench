# foldbench 结构评测报告审计与可比性报告

- 任务：`contrib/plans/PROTEIN-TASKS.md` D 项（对应 `contrib/plans/PROTEIN.md` C 节）
- 审计对象：`projects/foldbench`（本地 HEAD `0933460c27ae7d4bdba0c5a7d43bcfd69ae3da82`，版本 `0.4.0`，分支 `main`）
- 交付目录：`projects/foldbench/docs/protein-report/`
- 边界：只读写本交付目录；未改 `src/`、`tests/`、`docs/datasets.md`、`docs/conventions.md` 或任何已有金标准；未提交、未推送、未运行模型、未从三维结构坐标重新计算指标、未做排名。
- 2026-12-21 追加（按用户指令）：官方 8 个 v1 冻结包已下载解压到 `local-frozen/`，并用现有 `foldbench pxm` / `foldbench-raw` / `runs-n-poses` / `compare` 完成包内重算对账与验证状态更新；原始 tarball 未改动。

## 0. 结论摘要

1. **compare 接口与既有测试已核对**：`src/foldbench/compare.py` 的 `Rate`、`selection_block`、`denominator_block`、`external_block`、`cross_model_block`、`build_report`、`render_html` 与 `foldbench compare` 子命令（`src/foldbench/cli.py:356-479`、解析器 `:644-666`）行为与文档一致；既有 11 项金标准测试（`tests/test_compare.py`）在隔离 Python 下重跑 **11 passed**。
2. **真实冻结包已本地就位并完成重算对账（2026-12-21）**：8 个官方 v1 包（PXMeter 六包 + `foldbench` + `runs-n-poses`）位于 `local-frozen/packages/` 与 `local-frozen/extracted/`；8/8 tarball 的完整 SHA-256 与 `docs/datasets.md` 截断前缀吻合（完整值见 `local-frozen/manifest.json`）。在解压包上运行现有 foldbench 命令后，**67/67 项核对全部通过**（`local-frozen/reconciliation/verification-summary.json`）：
   - **PXMeter 六包**：合计 **8,712 条已发布行 / 33,188 个数字**全部对账通过，最大偏差 **5.00e-05**；每包的行数、数字数、最大偏差与 `docs/datasets.md` 表格逐项一致（见 §2.2、§3.1）。
   - **外部 FoldBench raw**：Protenix-v1 与 Protenix-v0.5.0 全部 8 个适配器家族重算完成；v1 的 drop-missing 比率 **75.54% / 53.29% / 63.93%**、missing-as-failure 比率 **75.27% / 51.74% / 62.90%**、monomer protein mean LDDT **0.8881 (n=334)** 以及测试钉住的 8 个 CSV 行数全部一致；DNA/RNA 与单体其余数值见 §3.2。
   - **runs-n-poses**：Protenix-v1 `rank/min_rmsd/first = 67.75% / 77.77% / 66.63%`（scored=3851，gap=10.02 pp），Protenix-v0.5.0 `64.78% / 75.30% / 64.29%`（scored=3850，gap=10.52 pp），全部一致；两个模型共同 pose 键集 **3,869**，共同集上 v1 2,607/3,847=**67.7671%**、v0.5.0 2,493/3,847=**64.8037%**（`foldbench compare` 实跑，无 winner）。
   - **发现一处文档口径不一致**：`README.md` / `docs/datasets.md` 把与 FoldBench README 的差距记为 `+7.1 / +17.6 / +12.2 pp` 并置于 drop-missing 语境；实测 drop-missing 差距为 **+7.36 / +19.16 / +13.23 pp**，而 `+7.1 / +17.6 / +12.2` 实际对应 **missing-as-failure** 口径（75.27/51.74/62.90 对 68.18/34.13/50.70）。本报告如实并列两种口径并标注该差异；未改动仓内 `README.md`/`docs/datasets.md`（超出本交付目录）。
3. **验证状态已更新**：§2.2 与 §3.1–§3.3 的已发布摘要现为 **本地已复核（verified/reconciled）**；仍属未验证的仅是上游 README 队列归因、issue #23、Chai-1、跨包共同 cluster 键集与上游 `ci_*`（不重算）等 §6 所列范围。
4. **以明确标记的 SYNTHETIC 小例演示**：`synthetic-bundle/`（所有标识符带 `SYNTHETIC` 前缀）通过现有适配器与 `compare` API 生成 `generated/synthetic-report.json` / `.html`，演示了单位、分母、覆盖、共同样本键集、排除原因与三种可比性状态；新增 22 项离线测试 **22 passed**（标准库 `unittest`，`python -I -B` 可直接运行，亦可被 pytest 收集）。
5. **边界核对通过**：零分母保持未定义（JSON 无 `rate_percent`，HTML 显示 `n/a`）；未知可比性状态与重复 block kind 抛 `ValueError`；`not_comparable` 外部值只保留在 `external` block，绝不并入 rates；全报告不出现 winner/排名列；运行时与合成输入 SHA-256 均由 `FrozenBundle` 校验。
6. **2026-12-22 补审**：8 个适配器家族 vs 上游 9 个任务的差异已定位为冻结包缺失 Protein–Peptide（51 个界面）；target queue 只能重建当前家族单元键/行网格与 `results/intersection_*` 目标集合，发布日期、README 2023-01/2024-01 时间队列、Peptide 目标身份等为资料缺口（见 `family-and-target-queue-audit.md`）。

## 1. 已有 compare 接口与测试核查

### 1.1 接口行为（`src/foldbench/compare.py`）

| 对象 | 位置 | 核查结果 |
|---|---|---|
| `Rate(successes, denominator, convention, coverage=None, units=None)` | `compare.py:38-66` | `denominator == 0` 时 `rate is None`；`to_dict()` 只在非 None 时写入 `rate_percent`（四舍五入 4 位），不会把零分母写成 `0.0`。可选 `coverage`/`units` 随 rate 输出。 |
| `selection_block(entries)` | `compare.py:69-89` | 同一批冻结单元在不同选择规则下的比率并排；`spread_pp = max - min`（至少 2 个非 None 值）；note 明示 “selection sensitivity, not a model ranking”。 |
| `denominator_block(entries)` | `compare.py:92-103` | 同一选择规则下“缺失单元计失败 vs 排除”的比率并排；覆盖率写在每个 rate 上。 |
| `external_block(entries)` | `compare.py:106-140` | `status` 必须属于闭集 `("reconciled", "partially_comparable", "not_comparable")`，否则抛 `ValueError("unknown comparability status ...")`；`value`/`unit`/`detail` 原样保存在 `references`，不进入 `rates`。 |
| `cross_model_block(models, per_model, common_units, unit_name)` | `compare.py:143-160` | 仅报告共同单元键集上的比率，显式给出 `common_units` 与 `unit`；note 明示 “without a winner”。 |
| `build_report(blocks)` | `compare.py:163-172` | 输出 `foldbench_version`（0.4.0）、`report_kind="convention-comparison"`、`blocks`；重复 `kind` 抛 `ValueError("duplicate block kinds: ...")`。 |
| `render_html(report)` | `compare.py:175-233` | 每个 block 一张表；external 用状态样式类；rate 为 None 时显示 `n/a`；无 winner 列。 |

### 1.2 CLI 接入（`src/foldbench/cli.py`）

- 子命令：`foldbench compare <pkg-dir> [--rnp-csv ...] [--rnp-csv2 ...] [--rnp-label1/2] [--fbr-family ...] [--fbr-model-dir] [--ext-readme FLOAT] [--json] [--html]`。
- 生成顺序与 block 类型：`--rnp-csv` → `selection`；`--rnp-csv2` → `cross_model`（对两模型 `pose_keys` 取交集，标签来自 `--rnp-label1/2`）；`--fbr-family` → `denominator`（drop-missing 与 missing-as-failure 各一条）；`--ext-readme` → `external`（写死的 FoldBench README 来源，状态恒为 `not_comparable`）。
- 无任何输入时返回码 2（`nothing to compare: pass --rnp-csv and/or --fbr-family`）；未知 family/rule 等 `ValueError` 由 `main` 捕获并返回 2。
- **接口边界（非缺陷，供使用者注意）**：
  1. CLI 只接入 runs-n-poses 与 FoldBench raw 两个适配器，**没有接入 PXMeter 轨道**（`pxm_structure` 的 `DockQ/LDDT/RMSD` 对比需另行扩展，不在本任务范围）。
  2. `--ext-readme` 只能生成写死来源的 `not_comparable` 条目；`reconciled` / `partially_comparable` 外部条目目前只能通过 `external_block` API 构造（本交付的 `offline_example.py` 即用 API 演示三种状态）。
  3. CLI 在一次运行中只打开一个 bundle 目录，全部 block 输入都从该目录读取；跨独立解压包的比较需要分别运行后在报告层对照，不能把不同 bundle 的键直接拼接。

### 1.3 既有测试重跑

- `tests/test_compare.py` 共 11 项（Rate 分母、零分母、selection/denominator/cross_model/external block、重复 block、golden JSON/HTML 无 winner、状态样式类）。
- 重跑命令（隔离 Python + 禁用缓存；脚本封装见 `rerun_existing_compare_tests.py`）：

```text
python -I -B projects/foldbench/docs/protein-report/rerun_existing_compare_tests.py
```

- 结果：`11 passed in 0.36s`（原始日志见 `.ri-evidence/existing_compare_tests.log`；任务开始前的既有记录 `.ri-evidence/protein/foldbench.log` 为 `11 passed in 0.21s`）。未修改该测试文件或其中 `GOLDEN` 金标准。

## 2. 来源、冻结包与本地复核环境

### 2.1 核查与本地化事实

- 上游检出（HEAD `0933460`）的 `git ls-tree -r --name-only HEAD` 共 32 个文件，仅含源码/测试/文档，没有 `artifacts/`、`*.csv`、`manifest.json`、`*.tar.gz`；`README.md` 与 `docs/datasets.md` 引用的 `artifacts/foldbench/m2-*`、`m3-raw-layer-20261202/` 不在上游检出中。
- **2026-12-21 按用户要求**：从 Protenix 官方基准文档 `docs/model_1.0.0_benchmark.md` 列出的 v1 链接下载 8 个官方包到 `local-frozen/packages/`，解压到 `local-frozen/extracted/`；完整来源、字节数、全量文件 SHA-256 见 `local-frozen/manifest.json` 与 `local-frozen/README.md`。
- 8 个 tarball 的完整 SHA-256 与 `docs/datasets.md` 截断前缀 **8/8 吻合**；原始 tarball 保持未修改。为让 `FrozenBundle.open` 校验输入，在各 `local-frozen/extracted/<包>/` 内用现有 `foldbench.data.write_manifest` 生成了 `manifest.json`（仅记录哈希，不改 CSV 内容）。
- 复核命令由 `local-frozen/run_reconciliation.py` 驱动（仅调用现有 `foldbench.cli`），结果核对由 `local-frozen/verify_summaries.py` 完成；CLI 输出与日志在 `local-frozen/reconciliation/`（`pxm/`、`foldbench_raw/`、`runs_n_poses/`、`compare/`、`run.log`、`verification-summary.json`）。

### 2.2 来源、版本与包级清单（已本地复核）

| 评测包 | 文档记录赛道 | 文档记录已发布行数 / 数字数 / 最大偏差 | 本地重算结果（已复核） | 核对状态 |
|---|---|---|---|---|
| `PXM-22to25-Ligand` | rmsd, dockq, lddt | 815 / 4,594 / 4.99e-05 | 815 / 4,594 / 4.99e-05（精确 4.9945e-05）；tracks: rmsd 138, dockq 204, lddt 473 行 | 一致 |
| `PXM-2024` | rmsd, dockq, lddt | 2,553 / 10,010 / 5.00e-05 | 2,553 / 10,010 / 5.00e-05；tracks: rmsd 206, dockq 784, lddt 1,563 行 | 一致 |
| `PXM-22to25-Ab-Ag` | dockq, lddt（无 RMSD） | 814 / 1,900 / 5.00e-05 | 814 / 1,900 / 5.00e-05；tracks: dockq 272, lddt 542 行 | 一致 |
| `PXM-2025` | rmsd, dockq, lddt | 1,833 / 6,970 / 5.00e-05 | 1,833 / 6,970 / 5.00e-05；tracks: rmsd 138, dockq 544, lddt 1,151 行 | 一致 |
| `PXM-2025-H2` | rmsd, dockq, lddt | 2,159 / 8,422 / 5.00e-05 | 2,159 / 8,422 / 5.00e-05；tracks: rmsd 172, dockq 664, lddt 1,323 行 | 一致 |
| `PXM-Legacy` | dockq, lddt | 538 / 1,292 / 4.99e-05 | 538 / 1,292 / 4.99e-05（精确 4.9890e-05）；tracks: dockq 216, lddt 322 行 | 一致 |
| **PXMeter 合计** | — | **8,712 / 33,188 / 5.00e-05** | **8,712 / 33,188 / 5.00e-05** | **一致** |
| 外部 FoldBench raw（`foldbench.tar.gz`） | 8 个适配器家族（接口 PP/Ab-Ag/蛋白-配体/蛋白-DNA/蛋白-RNA + 单体 protein/DNA/RNA）；每模型另有 2 个 `_ost` DNA/RNA CSV（DockQ 列全空，适配器不注册） | 包内无 summary rows；测试钉住 v1 的 8 个 CSV 行数与 PP/Ab-Ag/Lig 比率、monomer protein LDDT | 见 §3.2；v1 与 v0.5.0 共 20 个 CSV（每模型 10 个）全部列入 manifest 并核对，其中适配器读取 8 个家族文件/模型；v1 钉值全部一致 | 一致 |
| runs-n-poses（`runs-n-poses.tar.gz`） | 每模型一个 per-pose CSV | 包内无 summary rows；文档记录 2 模型 × 3 规则与 scored 数 | 行数 108,363 / 108,265；3 规则比率、scored、gap 全部一致；共同键集 3,869 | 一致 |
| Chai-1 | 无 results 级包（仅 427 个 PoseBusters 预测 PDB） | — | 未下载/不适用（无已发布结果摘要可审计） | 不适用 |
| Boltz #636（M0） | 亲和力冻结包（Pearson R） | — | 不属于结构评测报告 → 本报告排除 | 不适用 |

> 包固定哈希：完整 SHA-256 已写入 `local-frozen/manifest.json`（8/8 与文档截断前缀吻合）；文档中的截断前缀不再是缺口。

## 3. 已发布结构评测摘要的可比性报告（已本地复核）

### 3.1 PXMeter 六包（本地已复核，reconciled）

| 维度 | 内容 |
|---|---|
| 来源 | Protenix 官方 benchmark packages（PXMeter），解压于 `local-frozen/extracted/PXM-*`；`docs/datasets.md:52-123` 与 `README.md:62-78` 为文档来源 |
| 评测对象（实测） | 六包共覆盖模型数：PXM-2024 7 个、PXM-2025 5 个、PXM-2025-H2 6 个、Ab-Ag 5 个、Ligand 5 个、Legacy 4 个（文档“5–7 个模型”一致）。`eval_dataset`：PXM-2024/PXM-2025/PXM-2025-H2/Ab-Ag/Ligand 仅 `RecentPDB`，Legacy 同时含 `RecentPDB` 与 `AF3-AB`。`eval_type` 去重数：12 / 12 / 11 / 4 / 5 / 2。`subset`：All、Antibody=False、Antibody=True、Monomer、Peptide（H2 与 Ab-Ag 另含 Cyclic-Peptide；Ligand 仅 All/Antibody=False/Monomer；Legacy 仅 All/Antibody=False/Antibody=True/Monomer）。ranker 含 `best`、众多 `best.*` 变体、`median`、`rand`、`worst` |
| 单位 | 每条已发布汇总行对应一组单元；底层单元是 **cluster**（`cluster_id`），发布行携带 `cluster_num` 作为该行聚类数。RMSD 行键 `(model, eval_dataset, ranker, subset)`；DockQ/LDDT 行键 `(model, eval_dataset, eval_type, ranker, subset)` |
| 分母 | 每个发布行的 `cluster_num`（聚类级分母）；聚合规则：cluster 内取均值 → 对 cluster 不加权平均。RMSD “好姿态” = ligand RMSD ≤ 2.0 Å（逐行，17 项 PoseBusters 检查逐项 0/1）；DockQ 阈值 0.23 但**有两种已发布口径**：`avg_dockq_avg_sr` 对 cluster 均值过阈值后再平均，`avg_dockq_sr_avg_sr` 对每行过阈值后在 cluster 内平均再平均；LDDT 为 cluster 均值再不加权平均 |
| 共同样本 | 本报告未跨包/跨模型计算共同 cluster 键集大小（仍需另行按 `cluster_id` 键集求交）；单包内每行 `cluster_num` 与逐行对账结果已由本地 CSV 验证 |
| 排除原因（已核对/文档记录） | ① `PXM-22to25-Ab-Ag` 无 RMSD 赛道（已实测：仅 dockq 272 + lddt 542 行，属不适用而非质量排除）；② `PXM-Legacy` 混 `RecentPDB`/`AF3-AB`：已实测其 216 条 DockQ 行在保留完整键时为 216 个唯一键，去掉 `eval_dataset` 后塌缩为 **162** 个唯一键（文档记最大 cluster 数偏差 61、影响 54 行，本报告未重算该最大偏差）；③ `eval_type`/`subset` 同属键，折叠会混合口径；④ 上游 `ci_*` bootstrap 列**不由 foldbench 重算**（不是排除单元）；⑤ 本地 `foldbench pxm` 对六包全部发布行对账通过，未出现缺失/零分母导致的行级例外 |
| 可比性说明 | 六包均用 `foldbench pxm <pkg> --track all` 在本地包上重算对账，结果与文档逐项一致：**8,712 行 / 33,188 个数字，最大偏差 5.00e-05**（精确 4.999999999999449e-05；四包最大偏差按文档舍入为 5.00e-05、Ligand/Legacy 为 4.99e-05）。其中 RMSD 行含 17 项 PoseBusters 检查（22 个数字/行）；DockQ 3 个数字/行（两个成功率 + `cluster_num`）；LDDT 2 个数字/行（`lddt` + `cluster_num`）。**状态：本地已复核（reconciled）**。两种 DockQ 成功率是不同发布口径，已实测差距随数据集变化：Ligand 26/204 行差 ≥0.10（最大 0.50）、PXM-2024 最大 0.075、Ab-Ag 最大 0.0496（文档 0.050，舍入一致），必须并排报告、不得择一静默替代。跨包只在相同轨道与完整键下可比，且本报告**不做排名** |
| 剩余缺口 | 跨包/跨模型共同 cluster 键集大小与缺失 cluster 明细未在本次计算；上游 `ci_*` 未重算（设计边界）；各包 `Summary_table*.csv` 不在 `foldbench pxm` 对账范围内 |

### 3.2 外部 FoldBench raw（本地已复核）

| 维度 | 内容 |
|---|---|
| 来源 | 外部 [FoldBench](https://github.com/BEAM-Labs/FoldBench)（Nature Communications 2025）由 Protenix 分发的 `foldbench.tar.gz`，解压于 `local-frozen/extracted/foldbench/`；完整 tarball SHA-256 见 `local-frozen/manifest.json` |
| 评测对象（实测） | 2 个模型目录 × 10 个 CSV = 20 个 CSV：适配器支持的 8 个家族（接口 PP / Ab-Ag / 蛋白-配体 / 蛋白-DNA / 蛋白-RNA + 单体 protein / DNA / RNA）各有 1 个有效文件；每模型另有 `interface_protein_dna_ost.csv`（33,000 行）与 `interface_protein_rna_ost.csv`（7,000 行）：v1 的两个 `_ost` 文件 `dockq_score` 全为空（实测非空 0 行），v0.5.0 的 `_ost` 非空行分别为 DNA 955 / RNA 418，适配器按精确文件名只读 `*_dockqv2.csv`。上游 9 个任务中第 9 个为 Protein–Peptide（51 个界面），冻结包与该适配器均无该家族文件；DNA `_dockqv2.csv` 有 319 个接口键而 `_ost.csv` 有 330 个（11 键仅在 `_ost`，见 `family-and-target-queue-audit.md`）。v1 钉住的 8 个 CSV 行数全部实测一致：PP 27,900、Ab-Ag 17,200、Lig 55,800、蛋白-DNA `_dockqv2` 31,900、蛋白-RNA `_dockqv2` 7,000、monomer protein 33,400、monomer DNA 1,400、monomer RNA 1,500 |
| 单位 | 接口：`(pdb_id, chain_id_1, chain_id_2)`（partner 列名随家族取 `interface_chain_id_*` 或 `native_chain_id_*`）；单体：`pdb_id` |
| 分母 | 接口总数（interfaces）与有至少一行非空指标的接口数（scored）。Protenix-v1（`rank` ranker，最高 `ranking_score`，并列取文件中最先出现者）：PP `279/278/1`；Ab-Ag `172/167/5`；DNA `319/319/0`；RNA `70/70/0`；蛋白-配体 `558/549/9`（interfaces/scored/missing）。Protenix-v0.5.0 各家族 interfaces/scored/missing 与 v1 相同。两种分母口径：**drop-missing** 分母 = scored；**missing-as-failure** 分母 = interfaces。单体无成功率，报告 mean LDDT |
| 已复核数值（Protenix-v1，rank） | drop-missing：PP **75.5396%**、Ab-Ag **53.2934%**、DNA **73.9812%**、RNA **68.5714%**、Lig **63.9344%**；missing-as-failure：PP **75.2688%**、Ab-Ag **51.7442%**、DNA **73.9812%**、RNA **68.5714%**、Lig **62.9032%**。成功数（由重算结果）：PP 210（210/278、210/279）；Ab-Ag 89（89/167、89/172）；Lig 351（351/549、351/558）。单体 mean LDDT：protein **0.8881**（n=334）、DNA **0.5682**（n=14）、RNA **0.6523**（n=15）。以上与 `docs/datasets.md` 及 `tests/test_frozen_packages.py` 钉值全部一致 |
| 已复核数值（Protenix-v0.5.0，rank） | drop-missing / missing-as-failure：PP **69.4245% / 69.1756%**；Ab-Ag **44.9102% / 43.6047%**；DNA **72.7273% / 72.7273%**；RNA **52.8571% / 52.8571%**；Lig **60.1093% / 59.1398%**。单体 mean LDDT：protein **0.8774**（n=334）、DNA **0.5061**（n=14）、RNA **0.6003**（n=15） |
| 成功判据（文档/适配器口径） | 蛋白-蛋白、抗体-抗原、蛋白-DNA、蛋白-RNA：DockQ ≥ 0.23（DNA/RNA 取 `*_dockqv2.csv`）；蛋白-配体：RMSD < 2.0 Å **且** LDDT-PLI > 0.8；单体：mean LDDT，无成功率。按接口不加权平均 |
| 共同样本 | 本报告未计算跨模型/跨家族共同接口数；包内无 summary rows，`results/intersection_*` 为逐预测值而非聚合；上游 README 的 “targets released after 2023-01” 队列在包内无发布日期 → **不可重建** |
| 排除原因 | ① 接口所有行指标为空/非有限 → `missing`，drop-missing 排除出分母、missing-as-failure 计分母失败（v1 实测 missing=1/5/0/0/9）；② 有有效指标但 `ranking_score` 为空 → 适配器报错，无法选 best；③ 家族文件必须精确匹配（DNA/RNA 只读 `_dockqv2.csv`，`_ost` 不注册该家族，已实测其 `dockq_score` 全空）；④ 单体不适用 missing-as-failure 成功率；⑤ 外部 README 队列不可匹配，不拼接任何 PDB ID |
| 可比性说明 | 包内自算值与文档/测试钉值一致（**本地已复核**；注意 `foldbench-raw` CLI 默认 `count_missing_as_failure=True`，直接输出 missing-as-failure 比率 75.27/51.74/62.90；drop-missing 口径经 `fbr.summarize_family(..., count_missing_as_failure=False)` 与 `foldbench compare --fbr-family` 复核为 75.54/53.29/63.93）。**与上游 FoldBench README 数字（Protenix 行：68.18% / 34.13% / 50.70%）相比仍为 `not_comparable`**：实测差距在 drop-missing 口径下为 **+7.36 / +19.16 / +13.23 pp**，在 missing-as-failure 口径下为 **+7.09 / +17.61 / +12.20 pp**；`README.md`/`docs/datasets.md` 所写 `+7.1 / +17.6 / +12.2 pp` 与后者吻合，却被置于 drop-missing 句子之后（文档表述不一致，见 §6）。差距仍**未归因**；issue #23 的方向性结论与其余已排除解释来自文档，未在本环境复验。**永不与 foldbench 自身 rates 合并排名** |
| 剩余缺口 | 上游 README 时间队列（2023-01/2024-01）不可重建、差距未归因；issue #23 未复验；跨模型共同接口数未计算；9 个上游任务 vs 8 个适配器家族已定位为缺失 Protein–Peptide（51 界面），Peptide 目标身份、DNA 11 个仅 `_ost` 键原因、README 330 vs 论文/包 334 蛋白单体差异仍属资料缺口（见 `family-and-target-queue-audit.md`） |

### 3.3 runs-n-poses（本地已复核）

| 维度 | 内容 |
|---|---|
| 来源 | 同一 Protenix benchmark 页的 `runs-n-poses.tar.gz`，解压于 `local-frozen/extracted/runs-n-poses/`；完整 tarball SHA-256 见 `local-frozen/manifest.json` |
| 评测对象（实测） | 蛋白-配体逐姿态指标，2 个模型：`Protenix-v1.csv`（108,363 数据行）、`Protenix-v0_5_0.csv`（108,265 数据行），与文档 “~108k 行”一致 |
| 单位 | **pose** = `(target, ligand_instance_chain)`；每个 pose 每 ligand instance 一行（含多 seed/sample 候选） |
| 分母（实测） | 有至少一行有效 RMSD 的 pose 记为 scored：Protenix-v1 `poses=3873, scored=3851, missing=22`；Protenix-v0.5.0 `poses=3872, scored=3850, missing=22`。全部行 RMSD 为空（或 `nan/inf/-inf`）的 pose 不计入分母、计入 `missing`。成功判据 RMSD < 2.0 Å（严格小于） |
| 已复核数值 | selection 规则并排（%）：`rank`（最高 `ranking_score`，并列取最早行）**67.7486 / 64.7792**；`min_rmsd`（包内 oracle，后见上界）**77.7720 / 75.2987**；`first`（文件顺序第一个有效行）**66.6320 / 64.2857**。rank→oracle 差距 **10.0234 / 10.5195 pp**（文档 10.02 / 10.52）。与 `docs/datasets.md` 和 `tests/test_frozen_packages.py` 钉值全部一致 |
| 共同样本（实测） | 两模型 pose 键集：v1 3,873、v0.5.0 3,872、**交集 `common_units = 3,869`**（仅 v1 有 4 个，仅 v0.5.0 有 3 个）。共同键集上：scored=3,847、missing=22；`rank` 成功率 v1 **2,607/3,847 = 67.7671%**、v0.5.0 **2,493/3,847 = 64.8037%**；`foldbench compare` 输出的 `cross_model` block 与逐项核对一致，不宣布 winner |
| 排除原因 | ① 全空/非有限 RMSD 的 pose → `missing`（两模型各 22 个），排除出 scored 分母并单独报告；② 有有效 RMSD 但 `ranking_score` 为空且规则为 `rank` → `AdapterError`；③ 其余规则（`min_rmsd`/`first`）在有效行内选择；④ 空 CSV/缺失文件报错，不静默当零 |
| 可比性说明 | 同一模型不同 selection 规则之间的差距是 **selection sensitivity（选择敏感性）**，不是模型质量排名；`min_rmsd` 是包内 oracle 上界，不能当作部署宣称；跨模型仅在 3,869 个共同 pose 键集上并排展示，不宣布 winner；本报告不排名 |
| 剩余缺口 | 两模型各 22 个被排除 pose 的键列表未在报告中展开（仍在本地 CSV 可查）；未做排名 |

### 3.4 明确不纳入本结构报告的对象

- **Boltz #636（M0）**：任务是亲和力预测（Pearson R，`log10(IC50/µM)`），不是结构评测指标；其 `matrix`/`retained` 身份审计与 bootstrap 属于亲和力赛道，本结构报告不引用其数字作为结构可比性依据。
- **Chai-1**：文档记录官方无 results 级数据包（仅 427 个 PoseBusters 预测 PDB），结构级适配器需参考结构 + RDKit 且延后；没有已发布结构摘要可供本报告审计。
- **PoseBusters 逐项失败画像 / 排名脆弱性研究**：文档引用的 `artifacts/foldbench/m2-*` 文件不在上游检出中，本交付也未重新下载；且排名脆弱性结论不是本报告的审计目标，本报告不复制其排名结论。

## 4. compare 契约与边界核对（对应 D 项要求）

| 核对点 | 期望（契约） | 本交付如何验证 | 结果 |
|---|---|---|---|
| 零分母 | `Rate(0,0).rate is None`；JSON 不含 `rate_percent`；HTML 渲染 `n/a`，绝不写成 `0.0%` | `test_rate_zero_denominator_is_undefined_not_zero`、`test_zero_denominator_html_renders_n_a`；合成全空 RMSD CSV 端到端 `test_all_blank_synthetic_poses_yield_undefined_rate_end_to_end`；`offline_example.py` 的 edge checks | 通过 |
| 未知口径/状态 | `external_block` 拒绝闭集外状态；适配器拒绝未知 selection rule / family；CLI 返回码 2 | `test_unknown_comparability_status_is_rejected`（6 个非法值）、`test_unknown_selection_rule_and_family_are_rejected`、`test_cli_compare_unknown_family_is_an_error` | 通过 |
| 重复块 | `build_report` 拒绝重复 `kind` | `test_duplicate_block_kinds_are_rejected`（selection 与 external 各一组） | 通过 |
| 不可比较情形 | `not_comparable` 值与状态原样保留在 `external.references`，不得进入任何 `rates`/`successes` 节点 | `test_not_comparable_stays_in_external_block_verbatim`、`test_external_references_never_appear_in_rates`、合成报告 external block 检查；真实 `foldbench_pp_compare.json` 中 README 68.18 仅在 external block | 通过 |
| 共同样本 | `cross_model` 只在共同单元键集上统计并声明 `common_units`/`unit` | 合成 bundle 共同键 = 3；真实 runs-n-poses 共同键 = **3,869**（`runs_n_poses_compare.json` 与逐键求交一致），模型 1 独有 4 个、模型 2 独有 3 个被排除 | 通过 |
| 无排名 | 任何 block/字段都不出现 winner/排名列；`selection` 的 spread 标注为敏感性 | `test_no_winner_or_leaderboard_language_leaks`（JSON + HTML）；真实 `runs_n_poses_compare.json` / `foldbench_pp_compare.json` 无 winner 字段且 CLI 打印 “no winner is declared” | 通过 |
| 适配器零分母边界 | `runs_n_poses.summarize` 在 0 个 scored pose 时返回 `success_rate=0.0`（历史哨兵值），报告层必须改用 `Rate(successes, denominator)` 才能保持未定义 | 合成全空 CSV 测试断言 adapter `scored=0` 而 compare `Rate.rate is None`；`offline_example.py` 全部通过 successes/denominator 构 Rate | 已记录，不修改适配器 |
| 冻结输入校验 | `FrozenBundle.open` 校验 manifest SHA-256，篡改即失败 | `test_tampered_copy_fails_hash_check`（仅临时副本篡改）、`test_manifest_hashes_are_verified_by_frozen_bundle`；8 个真实包各自 manifest 校验通过后完成对账 | 通过 |
| 真实数据 compare | 在本地冻结包上生成 selection/cross_model 与 denominator/external 报告 | `local-frozen/reconciliation/compare/runs_n_poses_compare.{json,html}`、`foldbench_pp_compare.{json,html}` | 通过 |

## 5. 明确标记的合成小例（SYNTHETIC，非真实基准数据）

所有合成输入位于 `synthetic-bundle/`；标识符带 `SYNTHETIC-`/`SYN` 前缀，文件夹与 `README.md` 首行即声明 **SYNTHETIC**；报告中的 source/convention 全部含 `SYNTHETIC (fabricated, not real benchmark data)`。合成 CSV 的列名严格沿用 `tests/test_runs_n_poses.py` 与 `tests/test_foldbench_raw.py` 中的真实适配器 schema，行值与判据是人工构造的极小例。

### 5.1 输入单元与排除原因

| 模型 / 文件 | 合成单元（pose 或 interface） | 有效记录 | 排除/缺失原因 | 结果 |
|---|---|---|---|---|
| `Protenix-v1.csv` | pose `SYNTHETIC-T1`（3 行：rank 0.5/0.8/0.7，RMSD 3.0/1.5/0.9） | 有 | — | rank→1.5 通过；oracle→0.9 通过；first→3.0 失败 |
| 同上 | pose `SYNTHETIC-T2`（2 行：rank 0.9/0.6，RMSD 4.0/1.0） | 有 | — | rank→4.0 失败；oracle→1.0 通过；first→4.0 失败 |
| 同上 | pose `SYNTHETIC-T3`（1 行 RMSD 为空） | 0 | 全部 RMSD 为空 → 排除出分母（`missing=1`） | 三规则均不计入 |
| 同上 | pose `SYNTHETIC-T4`（1 行 rank 0.9，RMSD 0.5） | 有 | 仅存在于模型 1 | 全量统计通过；**共同键集中排除** |
| `Protenix-v0_5_0.csv` | pose `SYNTHETIC-T1`（rank 0.9/0.6，RMSD 2.5/1.0） | 有 | — | rank→2.5 失败；oracle→1.0 通过；first→2.5 失败 |
| 同上 | pose `SYNTHETIC-T2`（1 行 rank 0.9，RMSD 0.5） | 有 | — | 三规则均通过 |
| 同上 | pose `SYNTHETIC-T3`（1 行 RMSD 为空） | 0 | 全部 RMSD 为空 → `missing=1` | 不计入 |
| `raw/Protenix-v1/interface_protein_protein_ost.csv` | 接口 `SYN1`（A–B；行 dockq 0.10 rank 0.9；dockq 0.40 rank 0.8） | 有 | rank-best=0.10（低于 0.23）失败 | — |
| 同上 | 接口 `SYN2`（A–C；单行 dockq 0.30） | 有 | 0.30 ≥ 0.23 通过 | — |
| 同上 | 接口 `SYN3`（A–D；单行 dockq 为空） | 0 | 全部 DockQ 为空 → `missing=1`，drop-missing 排除、missing-as-failure 计失败 | — |

### 5.2 生成的合成报告结果（`generated/synthetic-report.json`）

| Block | 条目 | successes/denominator | rate_percent | coverage / units | 说明 |
|---|---|---|---|---|---|
| `selection` | SYNTHETIC rank (highest ranking_score) | 2/3 | 66.6667 | 3 / 4 | 模型 1 全量；spread_pp = **66.6667**（不是排名） |
| `selection` | SYNTHETIC in-package oracle (min RMSD) | 3/3 | 100.0 | 3 / 4 | 包内 oracle，后见上界 |
| `selection` | SYNTHETIC first valid row in file order | 1/3 | 33.3333 | 3 / 4 | 文件顺序规则 |
| `denominator` | SYNTHETIC missing units excluded (drop-missing) | 1/2 | 50.0 | 2 / 3 | 缺失接口 `SYN3` 排除出分母 |
| `denominator` | SYNTHETIC missing units counted as failures | 1/3 | 33.3333 | 2 / 3 | 同一选择下把缺失计失败 |
| `cross_model` | SYNTHETIC Protenix-v1 | 1/2 | 50.0 | 2 / 3 | 仅在 3 个共同 pose 键上；`SYNTHETIC-T4` 被排除 |
| `cross_model` | SYNTHETIC Protenix-v0.5.0 | 1/2 | 50.0 | 2 / 3 | 仅在 3 个共同 pose 键上；不宣布 winner |
| `external` | SYNTHETIC external summary A / B / C | —（非 rate） | — | — | 值 70.0 / 72.5 / 80.0（%）原样保留；状态依次 `reconciled` / `partially_comparable` / `not_comparable`；不进入任何 rates |

`generated/edge-checks.json` 记录并断言：

- **零分母**：`Rate(0,0).rate = null`，`rate_percent_present = false`，HTML 渲染 `n/a`；
- **未知状态**：`status="reproduced"` 被拒绝，`ValueError: unknown comparability status 'reproduced'; expected one of ('reconciled', 'partially_comparable', 'not_comparable')`；
- **重复块**：两个 `selection` 块被拒绝，`ValueError: duplicate block kinds: ['selection', 'selection']`；
- **不可比较**：`not_comparable` 值 80.0 保留在 external block，未并入 rates。

`generated/synthetic-run-meta.json` 记录 `synthetic: true`、foldbench 版本 0.4.0、合成 bundle 三个 CSV 的 SHA-256：
`Protenix-v1.csv` `49ca4e10…75dd9ec`、`Protenix-v0_5_0.csv` `238163c8…5f8f6b7`、`raw/Protenix-v1/interface_protein_protein_ost.csv` `0f3a4656…fbc70c`（完整值见文件与 `synthetic-bundle/manifest.json`）。

复跑命令：

```text
python -I -B projects/foldbench/docs/protein-report/offline_example.py
python -I -B projects/foldbench/docs/protein-report/test_protein_report.py
```

两次运行 `generated/` 的 4 个输出文件逐字节一致（`test_offline_example_outputs_are_byte_identical_across_runs` 断言）。

## 6. 验证状态与剩余缺口

### 6.1 已关闭（2026-12-21 本地复核）

1. **原始冻结包缺失** → 已按用户要求放入 `local-frozen/`（8 个 tarball + 解压目录 + 各自 manifest + 全量文件哈希）。
2. **包固定哈希截断** → 8 个 tarball 的完整 SHA-256 已计算并记录于 `local-frozen/manifest.json`，与文档截断前缀 8/8 吻合。
3. **PXMeter “8,712 行 / 33,188 数字 reconciled”** → 本地 `foldbench pxm` 六包实跑通过，逐包与合计全部一致（67 项核对全过）。
4. **FoldBench raw 包内自算值** → v1 的 drop-missing / missing-as-failure 比率、interfaces/scored/missing、monomer protein mean LDDT、8 个 CSV 行数全部复核一致；v0.5.0 全家族重算结果已记录。
5. **runs-n-poses 表与分母** → 两模型 3 规则比率、scored、gap、行数全部复核一致；`missing=22/22` 与 `common_units=3,869`、共同集比率均已实测并写入 §3.3。
6. **FoldBench raw 缺失的 DNA/RNA 与单体摘要** → 已由本地重算补齐（§3.2）。
7. **9 个上游任务 vs 8 个适配器家族差异（2026-12-22 补审）** → 已定位为冻结包缺失 Protein–Peptide（51 个界面）；同时完成 target queue 可重建/不可重建边界审计（`family-and-target-queue-audit.md`、`.ri-evidence/family-queue-audit.json`）。

### 6.2 资料缺口与未验证项

1. **资料缺口（不可重建）**：上游 FoldBench README 的 2023-01/2024-01 时间队列不可从包内重建（84 个冻结 CSV 表头均无日期列），差距仍**未归因**；issue #23 及“已排除解释”仅转录自文档，未在本环境复验。**可重建部分**（各家族单元键/行网格与 SHA-256、`results/intersection_all`/`intersection_af3` 目标集合、`runs-n-poses` 目标 ID 清单）见 `family-and-target-queue-audit.md` 与 `.ri-evidence/family-queue-audit.json`。该队列属资料缺口，不是环境问题。
2. **文档口径不一致（新发现，未改仓内文档）**：`README.md` / `docs/datasets.md` 将 `+7.1 / +17.6 / +12.2 pp` 置于 drop-missing 语境，但实测该组数字等于 missing-as-failure 差距（+7.09/+17.61/+12.20）；drop-missing 差距为 +7.36/+19.16/+13.23 pp。`docs/` 不在本交付可写范围，仅在此记录。
3. **已定位（2026-12-22 补审）**：上游 9 个任务 = 6 接口 + 3 单体，比 8 个适配器家族多出 **Protein–Peptide（51 个界面）**，冻结包无任何 peptide 文件；每模型 10 个 CSV 中另外 2 个是未注册的 `_ost` DNA/RNA 变体（v1 DockQ 全空；v0.5.0 非空 955/418 行）。DNA `_dockqv2` 319 vs 上游/`_ost` 330（11 键仅在 `_ost`，原因未知）；README 330 vs 论文/包 334 蛋白单体差异未解。`1823 = 1761 + 11 + 51` 的计数关系已入校验测试；剩余细项保持资料缺口，不猜测、不补造历史。
4. **PXMeter 剩余项**：跨包/跨模型共同 cluster 键集大小与缺失 cluster 明细未计算；上游 `ci_*` bootstrap 列按设计不重算；`Summary_table*.csv` 不在对账范围；Legacy “最大 cluster 数偏差 61” 未重算（216→162 唯一键已复核）。
5. **FoldBench raw 剩余项**：跨模型共同接口数未计算；`results/intersection_*` 未作为聚合使用。
6. **runs-n-poses 剩余项**：两模型各 22 个被排除 pose 的键列表未展开；未做任何排名。
7. **Chai-1**：官方无 results 级数据包（仅 427 个 PDB），无已发布摘要可审计；结构级适配器延后。
8. **CLI 覆盖范围**：`foldbench compare` 未接 PXMeter 轨道；`--ext-readme` 只能产出写死来源的 `not_comparable` 条目，其他外部状态只能经 Python API `external_block` 构造；单次 CLI 运行只读一个 bundle。
9. **适配器边界**：`runs_n_poses.summarize` 在零 scored pose 时返回 `success_rate=0.0`（哨兵）；报告层使用 `compare.Rate(successes, denominator)` 才不会把无分母误写成 0%。未改适配器。
10. **按边界未执行**：未运行任何模型；未从三维结构坐标重算生物结构指标（foldbench 仅对冻结包内已发布 CSV 做口径重算对账）；未做排名；未修改上游 `src/`、`tests/`、`docs/`、tarball 或金标准。

## 7. 仓内与交付来源索引

| 主题 | 文件 |
|---|---|
| compare 实现与语义 | `src/foldbench/compare.py:1-233` |
| compare CLI 接线与参数 | `src/foldbench/cli.py:356-479`、`:644-673` |
| PXMeter 口径与适配器 | `src/foldbench/adapters/pxm_structure.py:155-230,246-495` |
| FoldBench raw / runs-n-poses 适配器 | `src/foldbench/adapters/foldbench_raw.py:65-313`、`runs_n_poses.py:36-167` |
| PXMeter / FoldBench raw / runs-n-poses 已发布摘要（文档） | `docs/datasets.md:52-203` |
| 口径总表（含 ranking 声明） | `docs/conventions.md:78-113` |
| M0–M4 状态摘要 | `README.md:55-110` |
| 既有 compare 金标准测试 | `tests/test_compare.py:1-198`（11 项） |
| 冻结包钉值（文档/测试） | `tests/test_frozen_packages.py:39-126` |
| 本地冻结包、来源与全量 SHA-256 | `docs/protein-report/local-frozen/{README.md,manifest.json,packages/,extracted/}` |
| 重算对账脚本与输出 | `docs/protein-report/local-frozen/{run_reconciliation.py,verify_summaries.py,reconciliation/}` |
| 核对汇总（67/67 通过） | `docs/protein-report/local-frozen/reconciliation/verification-summary.json` |
| 本交付与证据 | `docs/protein-report/{README.md,offline_example.py,test_protein_report.py,synthetic-bundle/,generated/,.ri-evidence/}` |
| 家族/任务差异与 target queue 边界审计 | `docs/protein-report/{family-and-target-queue-audit.md,audit_families_and_queue.py,test_family_queue_audit.py}`、`.ri-evidence/family-queue-audit.json` |

> 本报告不做排名，不从三维结构重算生物结构指标，不运行模型；`not_comparable` 外部数字从不与 foldbench 自身 rates 合并；无法匹配目标时未拼接任何结构编号。
