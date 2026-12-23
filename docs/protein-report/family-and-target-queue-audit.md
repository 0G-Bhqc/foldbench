# FoldBench 8 个适配器家族 vs 9 个任务、以及历史 target queue 可重建边界

- 日期：2026-12-22；只读核对对象：仓内适配器源码、`local-frozen/extracted/` 冻结包、上游公开 FoldBench README 与 Nature Communications 论文（DOI `10.1038/s41467-025-67127-3`）。
- 机器可读结果：`.ri-evidence/family-queue-audit.json`（由 `audit_families_and_queue.py` 生成；校验测试 `test_family_queue_audit.py`）。
- 范围：不运行模型、不重算结构指标、不下载数据、不改冻结包/源码/既有金标准；无法从现有文件恢复的内容一律标为**资料缺口**，不猜测、不补造历史。

## 1. 现有适配器注册核对

`src/foldbench/adapters/registry.py` 的通用 `REGISTRY` 只有两个条目：`boltz-community636`（亲和力）与 `pxm-structure`。外部的 `foldbench_raw` 与 `runs_n_poses` 是模块/CLI 适配器（由 `foldbench foldbench-raw`、`foldbench runs-n-poses` 与 `foldbench compare` 直接 import），**不经过** `REGISTRY`。

`foldbench_raw.py` 实际声明的家族共 **8 个**（5 个接口 + 3 个单体）：

| 类别 | family | 读取文件后缀 | 指标/判据 |
|---|---|---|---|
| 接口 | `interface_protein_protein` | `_ost.csv` | DockQ ≥ 0.23 |
| 接口 | `interface_antibody_antigen` | `_ost.csv` | DockQ ≥ 0.23 |
| 接口 | `interface_protein_ligand` | `_ost.csv` | RMSD < 2.0 Å 且 LDDT-PLI > 0.8 |
| 接口 | `interface_protein_dna` | `_dockqv2.csv` | DockQ ≥ 0.23 |
| 接口 | `interface_protein_rna` | `_dockqv2.csv` | DockQ ≥ 0.23 |
| 单体 | `monomer_protein` | `_ost.csv` | mean LDDT |
| 单体 | `monomer_dna` | `_ost.csv` | mean LDDT |
| 单体 | `monomer_rna` | `_ost.csv` | mean LDDT |

冻结包（`foldbench.tar.gz`，SHA-256 `5a4ba54f…20a1e0b4`）每个模型目录恰好 **10 个 CSV**：8 个是上述已注册家族文件，另 2 个是未注册的 `interface_protein_dna_ost.csv`（33,000 行 / 330 个接口键）与 `interface_protein_rna_ost.csv`（7,000 行 / 70 个接口键）。适配器按精确文件名只读 DNA/RNA 的 `_dockqv2.csv`，这 2 个 `_ost` 文件**不是第 9 个任务家族**。

- v1 的两个 `_ost` 文件 `dockq_score` 全空（非空 0 行）；**v0.5.0 并非全空**（DNA 955 行、RNA 418 行非空）——此前报告 §3.2 将该描述泛化到两模型，此处更正。
- DNA `_dockqv2.csv` 只有 **319** 个接口键；`_ost.csv` 有 **330** 个，差 11 个键（仅存在于 `_ost`，两端模型的 11 键相同）。这 11 个键为：`7uyn-assembly1|A|B`、`7uyn-assembly1|A|C`、`7uyo-assembly1|A|C`、`7uyp-assembly1|A|B`、`7uyp-assembly1|A|C`、`8cs0-assembly1|A|B`、`8cs0-assembly1|A|C`、`8pw0-assembly1|A|B`、`8q43-assembly1|A|C`、`8rpx-assembly1|A|F`、`8sv3-assembly1|A|D`。为何 `_dockqv2` 缺少这 11 个键在包内无说明（资料缺口）。
- RNA 的 `_ost.csv` 与 `_dockqv2.csv` 键集完全相同（70 个）。
- 两个模型的 8 个已注册家族键集逐一家族一致；每个单元恰好 100 行 = 20 个 seed（101–120）× 5 个 sample（0–4）。论文 Methods 写的是 5 seeds × 5 samples（25 次预测）；包内实际列出的 seed 网格不同，原因未在包内说明，只记录为观测差异。

## 2. 9 个上游任务 vs 8 个适配器家族

上游 [FoldBench README](https://github.com/BEAM-Labs/FoldBench)（只读核对 2026-12-22）与[论文 DOI:10.1038/s41467-025-67127-3](https://doi.org/10.1038/s41467-025-67127-3)（摘要与 Methods）列出 **9 个预测任务** = 6 个接口类型 + 3 个单体类型：

| 上游任务 | README 目标数 | 论文目标数 | 冻结包唯一键数（v1=v0.5.0） | 适配器已注册 | 说明 |
|---|---:|---:|---:|---|---|
| Protein–Protein | 279 | 279 | 279 | 是 | 一致 |
| Antibody–Antigen | 172 | 172 | 172 | 是 | 一致 |
| Protein–Ligand | 558 | 558 | 558 | 是 | 一致 |
| Protein–RNA | 70 | 70 | 70 | 是 | `_ost` 与 `_dockqv2` 键集相同 |
| Protein–DNA | 330 | 330 | **319**（适配器）；`_ost` 330 | 是（只读 `_dockqv2`） | 11 个键仅在 `_ost`，适配器分母少 11 |
| **Protein–Peptide** | **51** | **51** | **无文件/0** | **否** | **冻结包中完全缺失，包内也无任何 `*peptide*` 文件** |
| Protein monomer | 330 | 334 | 334 | 是 | 上游 README 写 330，论文与包内均为 334（上游文档间差异） |
| DNA monomer | 14 | 14 | 14 | 是 | 一致 |
| RNA monomer | 15 | 15 | 15 | 是 | 一致 |

**结论**：文档“9 个任务家族”与“8 个适配器家族”的差异来自 **Protein–Peptide（51 个界面）**——它出现在上游 README/论文中，但 Protenix 分发的 `foldbench.tar.gz` 没有对应 raw CSV，`foldbench_raw` 也未注册该家族。按论文计数（蛋白单体取 334）求和为 **1823** 个任务目标项；冻结包 8 个适配器家族合计 **1761** 键，加上仅存在于 DNA `_ost` 的 11 键为 **1772**，再加缺失的 Protein–Peptide **51** 键正好 **1823**。没有发现隐藏的第 9 个家族文件；10 CSV/模型中的另外 2 个是未注册的 `_ost` 变体文件。

## 3. 历史 target queue：哪些能由仓内冻结包重建，哪些不能

上游 README 给出两个时间队列：“Results on targets released after 2023-01 (full set)”与“Results on targets released after 2024-01”；论文 Methods 写筛选范围为 PDB 条目在 **2023-01-13 之后、2024-11-01 之前**沉积。仓内 8 个冻结包（含 PXMeter 6 包、`foldbench`、`runs-n-poses`）共扫描 **84 个 CSV 表头**，均**没有任何** `date/release/deposit/year/month/time` 类列。

### 可由仓内冻结包重建（已写入 `family-queue-audit.json`）

- 每个家族、每个模型的**单元键集合**、行数、键集合 SHA-256 与唯一 PDB ID 集合：例如 v1 唯一键数 279/172/558/70/319/334/14/15（对应 PDB 数 239/113/554/49/183/334/14/15），两模型 8 个家族键集完全一致。
- 每单元 100 行的 seed×sample 网格（20×5）以及各 CSV 精确行数。
- `results/intersection_all` 与 `results/intersection_af3` 的逐家族目标子集与计数：8 个家族齐全、每表只有 `Protenix-v1` 与 `Protenix-v0.5.0` 两个模型标签；所有家族的 `intersection_all` 的 PDB 键集与单元键集都是 `intersection_af3` 的子集（如蛋白-配体：all 438 PDB / 882 行，af3 543 PDB / 1094 行；单体蛋白：all 287，af3 334）。两表的**选择语义**（“all”“af3”分别代表什么筛选）在冻结包与本次读取的 README 中没有定义——只能重建目标集合，不能断言其等于 README 的某个时间队列。
- `runs-n-poses` 的 target 字符串与 PDB 前缀清单：2,426 个唯一 target、2,412 个 PDB 前缀；与 FoldBench v1 蛋白-配体 554 个 PDB **零重叠**，是另一套更大的目标集合，不能用来补 FoldBench 队列。
- 观测到的家族文件清单（8 个已注册 + 2 个未注册 `_ost`），以及包内不存在 Protein–Peptide 文件。

### 不能恢复（资料缺口，不猜测、不补造）

1. **target 的发布日期/沉积日期及 README 2023-01 / 2024-01 队列归属**：冻结包所有 CSV 无日期列，也没有目标元数据表；不能用 PDB ID 推断日期或回填。
2. **51 个 Protein–Peptide 目标的身份与键**：包内无任何 peptide 文件或目标清单，上游只给出总数 51。
3. **上游 target master list / 队列顺序 / 被排除或推理失败而未出现在 raw CSV 的目标**：冻结包只含已有预测行，没有尝试过的目标清单。
4. **DNA 的 11 个 `_ost`-only 接口为何不在 `_dockqv2`**：只观测到键差，包内无解释或元数据。
5. **README 330 vs 论文/包内 334 的蛋白单体数差异原因**：属于上游文档间差异，无法由冻结文件判定。
6. **`intersection_all` / `intersection_af3` 的选择准则**，以及 **README 排行榜对应的上游评测运行版本 / 失败预测队列（issue #23）**：不在冻结包中，保持为未复验的资料缺口。

## 4. 复跑与证据

```powershell
# 生成/刷新机器可读审计结果（只读本地冻结包）
python -I -B -X utf8 projects/foldbench/docs/protein-report/audit_families_and_queue.py
# 13 项家族与边界校验测试（含从冻结包重算并与 .ri-evidence 结果比对）
python -I -B -X utf8 projects/foldbench/docs/protein-report/test_family_queue_audit.py
```

- 审计结果：`.ri-evidence/family-queue-audit.json`；运行日志：`.ri-evidence/family_queue_audit.log`、`.ri-evidence/family_queue_tests.log`。
- 本说明只关闭“文档 9 个任务 vs 实际 8 个适配器家族命名差异”的资料缺口：第 9 个是冻结包缺失的 Protein–Peptide；并明确 target queue 的可重建/不可重建边界。未改变既有 67/67 对账结论或任何冻结包/源码/金标准。
