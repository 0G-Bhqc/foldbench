# foldbench 结构评测报告审计（任务 D 交付）

本目录是 `contrib/plans/PROTEIN-TASKS.md` D 项的唯一交付位置：
`projects/foldbench/docs/protein-report/`。未改动 `src/`、`tests/`、既有
`docs/datasets.md`/`docs/conventions.md`、冻结包或任何已有金标准。

## 交付物

| 文件 | 用途 |
|---|---|
| [`comparability-report.md`](comparability-report.md) | 主报告：compare 接口核查、仓内可用已发布结构摘要的来源/单位/分母/共同样本/排除原因/可比性、SYNTHETIC 小例说明、缺口与未验证项 |
| `synthetic-bundle/` | **明确标记的 SYNTHETIC** 合成输入（非真实基准数据）：两个 runs-n-poses CSV + 一个 FoldBench raw 家族 CSV + `manifest.json`（SHA-256 由 `foldbench.data.write_manifest` 生成）+ `README.md` |
| `offline_example.py` | 可复跑离线示例：通过现有 `foldbench.compare` API 与适配器从合成 bundle 生成四块报告，并执行零分母/未知状态/重复块/不可比较边界检查 |
| `test_protein_report.py` | 22 项标准库 `unittest` 测试（兼容 pytest 收集），全部只用合成 bundle 或临时目录 |
| `rerun_existing_compare_tests.py` | 在隔离 Python 下重跑既有 `tests/test_compare.py`（11 项金标准，不改测试文件） |
| `generated/` | `offline_example.py` 的确定性输出：`synthetic-report.json`、`synthetic-report.html`、`synthetic-run-meta.json`、`edge-checks.json`（均声明 SYNTHETIC） |
| `.ri-evidence/` | 本交付目录自己的证据台账 `evidence.jsonl` 与对应运行日志（不触碰根 `.ri-evidence/`） |
| `local-frozen/` | **2026-12-21 按用户要求追加**：官方 Protenix v1 的 8 个真实冻结包（`packages/*.tar.gz`）、解压目录（`extracted/`，含 32 个 `*_results.csv`/`*_details.csv` 及 `foldbench`/`runs-n-poses` raw CSV，各包内已生成 `manifest.json`）、`manifest.json`（全量 SHA-256）、`README.md`、`run_reconciliation.py` / `verify_summaries.py` 与 `reconciliation/` 对账输出；tarball 前缀 8/8 吻合，**重算对账 67/67 项通过** |
| [`family-and-target-queue-audit.md`](family-and-target-queue-audit.md) | **2026-12-22 追加**：核对 8 个适配器家族 vs 上游 9 个任务（缺失的 Protein–Peptide 51 界面）、DNA `_dockqv2` 319 vs `_ost` 330 键、target queue 可重建/不可重建边界 |
| `audit_families_and_queue.py` / `test_family_queue_audit.py` | 家族与队列边界的只读审计脚本（写 `.ri-evidence/family-queue-audit.json`）及 13 项标准库校验测试 |

## 复跑命令

以下命令使用 `python -I -B`（隔离模式、不写字节码），不写测试缓存（pytest 加 `-p no:cacheprovider`），不安装任何依赖、不联网、不运行模型：

```powershell
# 1) 离线示例（仅标准库 + 仓内 foldbench src；重写 generated/ 为相同字节）
python -I -B projects/foldbench/docs/protein-report/offline_example.py

# 2) 新增 22 项离线测试（仅标准库 unittest）
python -I -B projects/foldbench/docs/protein-report/test_protein_report.py

# 3) 既有 11 项 compare 金标准测试（需解释器已有 pytest；不修改测试）
python -I -B projects/foldbench/docs/protein-report/rerun_existing_compare_tests.py

# 4) 在 local-frozen 真实冻结包上重跑 foldbench 重算对账（需已有 local-frozen/extracted 与各包 manifest）
python -I -B projects/foldbench/docs/protein-report/local-frozen/run_reconciliation.py

# 5) 核对对账结果与文档摘要（67 项检查；输出 verification-summary.json）
python -I -B projects/foldbench/docs/protein-report/local-frozen/verify_summaries.py

# 6) 家族与 target queue 边界审计（只读 local-frozen；写 .ri-evidence/family-queue-audit.json）
python -I -B projects/foldbench/docs/protein-report/audit_families_and_queue.py

# 7) 新增 13 项家族/队列校验测试（只读冻结包 + 临时目录）
python -I -B projects/foldbench/docs/protein-report/test_family_queue_audit.py
```

可选临时输出目录：`offline_example.py --out-dir <dir>`（测试内部即用临时目录验证两次运行逐字节一致）。

解释器说明：步骤 1、2 只依赖 Python 标准库，任意 Python 3.13（如 PATH 上的 `python`，3.13.15，
无 pytest）与带 pytest 的 Anaconda 解释器（3.13.9，含 pytest 8.4.2）均已验证通过；步骤 3
需要解释器内已安装 pytest，PATH 的 `python` 不具备该模块，请改用带 pytest 的解释器执行同一脚本
（本次日志由 Anaconda 解释器生成）。依赖 `generated/` 的新增测试有两项
（`test_manifest_hashes_are_verified_by_frozen_bundle` 读取 `synthetic-run-meta.json`，
`test_committed_generated_artifacts_match_fresh_run` 校验 4 个产物与重跑逐字节一致），
因此请保留本目录的 `generated/`。

## 本次实际结果

- `offline_example.py`：退出码 0；合成报告 4 个 block（`selection` / `denominator` / `external` / `cross_model`）；selection 为 rank `2/3`、oracle `3/3`、first `1/3`（spread `66.6667 pp`）；denominator 为 drop-missing `1/2`、missing-as-failure `1/3`（coverage `2`、units `3`）；cross_model `common_units=3`（pose），两模型均 `1/2`；external 3 条（`reconciled` / `partially_comparable` / `not_comparable`，均为 SYNTHETIC 虚构值）。
- `test_protein_report.py`：**22 tests OK**（标准库运行）；pytest 收集同样 **22 passed**。
- 既有 `tests/test_compare.py`：**11 passed**（隔离 Python 重跑，`-p no:cacheprovider`）。
- `local-frozen/run_reconciliation.py`：退出码 0；`foldbench pxm` 六包（8,712 行 / 33,188 数字，最大偏差 5.00e-05）、`foldbench-raw` 两模型、`runs-n-poses` 两模型、`foldbench compare` 两次均成功并写出 `local-frozen/reconciliation/`。
- `local-frozen/verify_summaries.py`：**67 checks total, 0 failed, all_pass=True**；PXMeter 六包与文档逐项一致；FoldBench raw v1/v0.5.0 全家族重算完成（v1 的 drop-missing 75.54/53.29/63.93、missing-as-failure 75.27/51.74/62.90、monomer protein LDDT 0.8881 均一致）；runs-n-poses 比率/scored/gap 一致，共同 pose 键集 `common_units=3,869`（共同集 v1 2,607/3,847=67.7671%、v0.5.0 2,493/3,847=64.8037%）。
- 发现一处文档口径不一致：文档把 `+7.1/+17.6/+12.2 pp` 写在 drop-missing 语境，但实测该组差值对应 missing-as-failure（drop-missing 实测差值为 +7.36/+19.16/+13.23 pp）；未改仓内 `README.md`/`docs/datasets.md`，已在主报告 §3.2/§6 标注。
- 日志与证据：`.ri-evidence/example.log`、`.ri-evidence/tests_unittest.log`、`.ri-evidence/tests_pytest_new.log`、`.ri-evidence/existing_compare_tests.log`、`.ri-evidence/local_frozen.log`、`.ri-evidence/reconciliation.log`、`.ri-evidence/evidence.jsonl`；重算 CLI 原始日志见 `local-frozen/reconciliation/run.log`，核对汇总见 `local-frozen/reconciliation/verification-summary.json`。
- 2026-12-22 家族/队列审计：`audit_families_and_queue.py` 确认 `foldbench_raw` 声明 8 个家族（5 接口 + 3 单体；通用 `registry.REGISTRY` 仅 `boltz-community636`/`pxm-structure`），冻结包每模型 10 个 CSV = 8 个已注册家族 + 2 个未注册 `_ost`（DNA/RNA）；上游 README/论文 9 个任务比适配器多出的正是 **Protein–Peptide（51 界面，包内无任何文件）**。计数关系 `1823 = 1761 + 11 + 51`（论文任务计数和 = 8 家族键 + DNA `_ost`-only 11 键 + Peptide 51）。DNA `_dockqv2` 319 vs `_ost` 330；v1 `_ost` DockQ 全空（0 行非空），**v0.5.0 `_ost` 非空 955/418 行**（更正此前泛化表述）。84 个冻结 CSV 表头均无日期列，故 README 2023-01/2024-01 时间队列、Peptide 目标身份、缺失/失败目标清单等为资料缺口；可重建的是各家族单元键/行网格与 `results/intersection_*` 目标集合。新增 `test_family_queue_audit.py` **13 tests OK**；既有 `test_protein_report.py` 仍 **22 tests OK**；`./project_env.ps1 foldbench` 22 tests OK exit 0。新日志/结果：`.ri-evidence/family-queue-audit.json`、`.ri-evidence/family_queue_audit.log`、`.ri-evidence/family_queue_tests.log`、`.ri-evidence/tests_unittest_recheck_20261222.log`、`.ri-evidence/project_env_selfcheck_after_audit_20261222.log`。

## 结论与边界

- **已通过**：compare 契约核对（零分母保持未定义、JSON 无 `rate_percent`、HTML 显示 `n/a`；未知状态与重复 block 被拒绝；`not_comparable` 不并入 rates；`cross_model` 仅用共同键集并声明 `common_units`；无 winner/排名列）；合成 bundle 的哈希校验与篡改检测；离线示例确定性；**local-frozen 8 个真实冻结包的 tarball 哈希前缀核对与包内重算对账（67/67）**。
- **仍未验证（环境/资料缺口，非失败）**：上游 FoldBench README 的 2023-01/2024-01 时间队列及差距归因不可由冻结包重建（**资料缺口**）；issue #23 未复验；9 个任务 vs 8 个适配器家族的差异已定位为冻结包缺失 Protein–Peptide（51 界面），但 Peptide 目标身份、DNA 11 个仅 `_ost` 键的原因、README 330 vs 论文/包 334 蛋白单体差异仍未解（**资料缺口**）；PXMeter 跨包共同 cluster 键集、`ci_*`、`Summary_table*` 未计算/不在范围；Chai-1 无 results 级摘要；未运行模型、未从三维结构坐标重算指标、未排名。主报告 §3.1–§3.3 已发布摘要现为本地已复核，§6 与 `family-and-target-queue-audit.md` 列明剩余缺口。
- **本地自检环境**：`project_env.py foldbench` 使用本机现有的 Anaconda 解释器运行通过（22 tests OK）；PATH 上的 `python`（LibreOffice 3.13.15）在 `project_env.py` 内部创建子进程时报 `PermissionError [WinError 5]`，该解释器下的自检标 **unverified**（普通环境缺口，不安装/不新建环境，改用现有 Anaconda 解释器完成）。
- 详见 [`comparability-report.md`](comparability-report.md) 第 6 节“验证状态与剩余缺口”。
