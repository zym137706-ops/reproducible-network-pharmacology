# 候选对选择与最小对接闭环（设计契约）

截至 2026-12-25，M1–M2（候选对提名、评审与阶段审计，受体检查与 G10 受体评审）已随 v0.4.0-alpha.1 预发布，不含对接。
M2 首切片（`rnp.receptors`：受体记录与残基映射 Schema、UniProt–PDB 映射及构建体一致性检查库，见 3.1）和 M2.2 离线命令 `rnp receptors check`（见 3.2）已实现；M2.3.2 接入 `rnp receptors review`。当前检查规则为 `v0.4.0-receptor-check.3`，包含保守尾段恢复和构建体风险记录；旧规则检查目录不在原位重放，须重跑到新目录。`g10-local-3` 的证据追溯、序列冲突评估与局部几何契约见 3.3。开发树已增加 M3.1 协议与准入复核库（见 3.4）与 M3.2 配体状态与构象库（见 3.5）；M3.3.1 已加固协议和原子映射契约（见 3.6），M3.3.2 配体 PDBQT 生成适配已在开发树实现（见 3.7），其一致性缺口由 M3.3.2.1 加固并已验收（见 3.8），M3.3.3 双索引与原子映射已在开发树实现（见 3.9），M3.3.4 独立重建已在开发树实现并通过验收（见 3.10，未发布），M3.3.5 七项互证已在开发树实现并通过验收（见 3.11，未发布），M3.3.6 配体准备记录整合已在开发树实现并通过验收（见 3.12，未发布），M3.4.1–M3.4.7 合成受体库已在开发树实现（见 3.13–3.19，未发布），详见[总规划](project-plan.zh-CN.md#73-m3-受体与配体准备)。
M3.5 合成搜索盒已通过 PR #7 合入主线。M3.6 合成准备命令见 [§3.21](#321-m36-合成准备命令)，仅在开发树实现。

关联：[总规划](project-plan.zh-CN.md)、[上游身份](upstream.md)、[ADR-0004](adr/0004-staged-upstream-and-docking.md)、[ADR-0005](adr/0005-structure-acquisition-boundary.md)。

## 1. 首版支持与不适用状态

v0.4 首版（自 v0.3 顺延）：有适合该问题的共晶参照、普通非共价小分子、固定受体准备协议与 Vina。
首版不承诺金属特殊参数、共价配体、大环、肽/蛋白对接或所有预测模型。
特殊体系保留 unsupported/needs_review 原因，不静默按普通小分子协议执行。
允许未来接收 AlphaFold/同源结构，但必须独立验证协议，不能通过扩大物种/来源 enum 冒充支持。

## 2. candidate_pairs.tsv 设计

| 字段组 | 内容 |
|---|---|
| 身份 | pair_id, compound_id, structure_id, target_uniprot, species, isoform/construct |
| 提名依据 | prediction_submission_ref, disease_evidence_refs, network_result_ref, selection_reason |
| 结构与位点 | receptor_id, chain/assembly, pocket_id, site_evidence_refs |
| 控制与决定 | control_ligand_id, protocol_id, eligibility_status, reason_codes, decision_ref |

一对可关联多个受体结构/配体状态；具体任务另由 docking_run_id 绑定。
不默认生成 hub × 全部成分笛卡尔积；所有候选、未选和不适用对保留。
前景/背景、STRING 阈值及排序方法变更须更新提名来源，不覆盖旧选择。
网络排名与对接分数不能合并成未经校准的亲和力或“机制证据分”。

### 2.1 M1 契约：`candidate_pairs.tsv`

候选对是一个注册化合物（一个注册结构）与一个蛋白（一个 UniProt 登录号）在一个物种下的配对。本节的 Schema 是
[`schemas/candidate_pairs_row.schema.json`](../schemas/candidate_pairs_row.schema.json)（行 Schema；表格是 TSV，单元格去首尾空白，
`properties` 的顺序即列顺序），契约测试在 `tests/unit/test_candidate_pair_schemas.py` 和 `tests/unit/test_pairs_nomination.py`，
提名库 `rnp.pairs` 只处理内存中的记录。读表、核对上游哈希和写出由 [M1.2 阶段](../src/rnp/analysis/pairs.py)负责。

**列（28 列）**

| 字段组 | 列 | 说明 |
|---|---|---|
| 身份 | `pair_id`, `group`, `compound_id`, `structure_id`, `submission_id`, `species`, `target_uniprot`, `metabolite_id` | 见下文“身份”；`metabolite_id` 只在入口 B 有值 |
| 提名依据 | `source_file`, `prediction_rows`, `n_prediction_rows`, `max_probability`, `gene`, `hgnc_id`, `mapping_status`, `mapping_conflict`, `ambiguous_symbols`, `n_protein_records`, `network_result`, `disease_intersection` | 预测行、基因映射、与交集的关系；见下文“追溯”和“同基因不同蛋白记录” |
| 准入与决定 | `eligibility_status`, `issue_codes`, `decision_source`, `decision_ref`, `rules_version`, `reviewer`, `reason_codes`, `disease_evidence_refs` | 见下文“准入状态与决定” |
| 结构与位点、控制 | —（本版没有这些列） | 受体、链/组装体、口袋、位点依据、对照配体与协议随 M2–M3 加入：一个候选对可对应多个受体（第 2 节），其记录形态由 M2 定义，这里不预占列 |

**身份。** `pair_id` 是 `PAIR-` 加 12 位十六进制：对 `compound_id`、`structure_id`、`target_uniprot`、`species` 依次以 U+001F
连接后取 SHA-256 的前 12 位。同一配对在任何运行中是同一个 ID，与行序无关；结构或蛋白变了就是另一对。`target_uniprot`
是单个 UniProt 登录号，ASCII 大写（与 `rnp acquire` 的约定相同），异构体保留后缀（如 `P35354-2`）。`species` 用运行配置的
写法（`Homo_sapiens`、`Mus_musculus`）。

**追溯。** 每一行都能由自身的列追回记录（`trace_pair`；任何一环断裂都指名）：`compound_id` → `compounds_registered.tsv`
→ `structure_id` 与提交状态（`compound_structures.tsv`）→ `submission_id`、导出文件和提交日志行（物种、`result_sha256`）
→ `source_file` 与 `prediction_rows`（`targets.tsv` 的 `row_number`，排序去重）→ 蛋白。入口 B 继续：`compound_id` →
`metabolite_id`（`metabolite_compound_map.tsv`）→ `metabolites_registered.tsv` 的特征记录。`pair_id`、`n_prediction_rows`、
`max_probability`（所列预测行的最高概率，写法同交集边）都与这些记录逐项核对。`mapping_status` 与 `ambiguous_symbols`
取该对第一条预测行（行号最小）的映射结果。

**同基因不同蛋白记录。** 交集对每个（组、化合物、基因）只留最高概率的一条记录（并列时保留 `targets.tsv` 中排在
前面的一条：同文件、同概率下按 target 名称、再按行号），`edges.tsv`
不带行号。提名回查 `targets.tsv`：同一化合物的每个蛋白记录各自成为一对，各带自己的预测行和概率。`n_protein_records`
是该化合物在该基因上的蛋白记录数，大于 1 时带 `multiple_protein_records`。`network_result` 说明本对与交集边的关系：
`edge_record`（本对的某条预测行就是边保留的记录）、`other_record`（边由该基因的另一条记录建立）、`none`（交集没有
该基因的边）。匹配边记录时核对 `source_file`、`submission_id`、target、common name、UniProt ID 和概率。
原交集产物不变（有测试）。

**预测行的分类。** 每条预测行都有交代：能成对的预测行恰好属于一对；复合靶标、多符号名和无 UniProt ID 的行不能成对，
按原因计数（`composite_target`、`multi_symbol_common_name`、`missing_uniprot_accession`），不静默消失。映射不到获批基因、
或符号与登录号冲突的行仍然成对，但没有基因（`gene` 为空，`network_result` 为 `none`，`disease_intersection` 为
`not_evaluated`），待审。同一蛋白的多条预测行必须映射到同一个基因，否则拒绝并列出行号（G3）。UniProt ID 不是单个
登录号时拒绝并列出文件和行号。分类用的是交集自己的函数（`rnp.analysis.intersect.classify_target`），两者不会漂移。

**问题代码**（`issue_codes`，排序、去重、分号连接，稳定词表）

| 代码 | 含义 |
|---|---|
| `no_decision_recorded` | 尚无成分—蛋白对评审决定，受体与位点另由 M2 核验 |
| `structure_undetermined` | 运行没有该化合物的注册结构（名称模式，或结构未登记） |
| `submission_not_verified` | 预测行的提交没有经日志核对：没有化合物阶段、没有日志行、`submission_id` 为空，或提交状态不是 `verified`、`verified_kind_unstated`、`reconstructed` |
| `gene_unmapped` | 至少一条预测行映射不到获批基因 |
| `gene_mapping_conflict` | 至少一条预测行的符号与登录号指向不同的基因 |
| `multiple_protein_records` | 同一化合物在同一基因上还有别的蛋白记录 |

**准入状态与决定。** `eligibility_status` 取 `included`、`excluded`、`needs_review`、`not_applicable`。`included` 与 `excluded`
只在记录了决定时出现（`decision_source` 为 `recorded`，带 `decision_ref`、`rules_version`、`reviewer`）；排除和待审的决定
至少要有一个 `reason_codes`（研究者的代码，词表自定）。没有决定时是 `needs_review`；没有注册结构时是 `not_applicable`，
此时不能纳入。提名只提议、不准入：没有记录决定的候选对不会是 `included` 或 `excluded`。

**与上游的核对。** `check_nomination` 返回问题清单，供后续命令拒绝与上游不一致的表。每行合 Schema 且可追溯，每条预测行
要么恰好属于一对，要么是交集排除的或不能成对的；每条带 UniProt ID 的交集边恰好有一对声明为它的记录；有基因的候选对
都有对应的边；`n_protein_records` 与预测行一致。输入重排不改变任何一对（有测试）。

**M1.1 一致性检查（2026-12-24，库级实现，未发布）**

- 以 `(compound_id, source_file, row_number)` 唯一定位预测，在排除和归并前拒绝重复键。追溯与交集共用映射前排除规则，复合靶标和多符号行不能被列为证据，也不会因与正常行共享登录号而被要求补入。
- `check_nomination` 按最小可成对行号重新取映射结果，复核 `hgnc_id`、`mapping_status`、`mapping_conflict` 和 `ambiguous_symbols`。从 `intersection_genes.tsv` 按组和基因复核 `disease_intersection`，无可用基因时应为 `not_evaluated`。
- 有显式文件绑定时，每条预测的来源须与注册文件一致，提交 ID 逐行匹配。已核验的提交必须有对应日志，物种及提交结构须一致。已声明的 `result_sha256` 须与 `export_sha256` 相符，只有上游明确记录 `submission_hash_not_declared` 时才允许未声明。库仅比较表内记录，实际文件哈希仍由后续 CLI 复核。

M1 不自动纳入。受体、位点、对照和协议记录由 M2–M3 补充，特殊化学体系的适用性留待 M3 评估。

### 2.2 M1.2 候选对提名命令

在 v0.4.0-alpha.1 预发布版源码中，完成 `rnp ingest stp` 和 `rnp intersect` 后可运行以下命令。示例沿用 README 的合成 quickstart。

```bash
uv run rnp pairs nominate --config examples/quickstart/run.yaml --intersect results/quickstart/intersect
uv run rnp manifest --run-dir results/quickstart/pairs --check-inputs
```

提名离线运行，不要求网络图或富集。默认在交集目录旁新建 `pairs/`，可用 `--out DIR` 指定新目录。
已有路径拒绝覆盖。先检查上游，再写临时目录，写出前重新计算输入哈希。如发现漂移，放弃临时输出。

| 文件 | 复核内容 |
|---|---|
| `candidate_pairs.tsv` | 第 2.1 节的 28 列。零候选仍写表头。每个候选仅为待评审或不适用 |
| [`pairs_audit.json`](../schemas/pairs_audit.schema.json) | 父阶段、输入哈希、提名规则版本、状态与歧义计数、未成对预测行及原因、候选表 SHA-256 |
| `run_manifest.json` | 清单 v2，含命令、参数、环境、输入、父阶段审计哈希与状态。上例的 `--check-inputs` 复查输入漂移，候选表哈希见审计 |

**输入链。** 从交集审计和清单定位 STP 阶段，核对配置、父审计、目标与注册表、HGNC 快照、疾病来源、交集表和原始导出。
如使用化合物登记或选择，继续检查结构表、提交日志、选择决定与名单。保留原始路径及文件，跨阶段不可混用同名文件。
合成 quickstart 未登记结构，4 对均为 `not_applicable`，另有 2 条多符号记录。阶段完成只说明完成了提名。

**入口 B。** 解析与登记可使用各自的配置，需保留原配置文件。登记时将补填后的草稿及 `stp_input.tsv` 记入登记清单，
将映射表哈希记入化合物审计。提名检查解析、代谢物导入、特征来源并重建映射。审计的 `bridge_verification`
记录 `manifest_and_rebuild`（新记录）、`legacy_rebuild`（旧记录只能核对重建内容，无法证明原映射文件字节未变）
或 `not_applicable`。提名不改写上游，不重新查询 PubChem。

**退出状态。** 完整提名返回 0。任一上游阶段不完整时默认返回 2，不写结果。只有显式使用 `--allow-partial`
才允许沿用 `partial` 或 `partial_override`，写出标为 `partial_override` 的结果并返回 3。
缺失文件、哈希漂移、无效父链或失败阶段均不可覆盖放行。未完成 G10 前不得把候选作为对接准入名单。

### 2.3 M1.3 候选对评审命令

评审只回答哪些成分—蛋白对值得继续核验。标为 `included` 的记录可进入 M2，仍需核对受体、位点和对照才能完成 G10。
请保留提名目录、原始配置及上游文件，在新的决定表中填写研究者决定。不要直接编辑 `candidate_pairs.tsv`。

**运行示例**　沿用第 2.2 节合成数据，使用[空白模板](../examples/quickstart/pair_decisions.tsv)即可复核 4 条无结构记录。
实际研究请复制模板到本地私有目录，填写后将 `--decisions` 指向副本。

```bash
uv run rnp pairs review --config examples/quickstart/run.yaml --pairs results/quickstart/pairs --decisions examples/quickstart/pair_decisions.tsv
uv run rnp manifest --run-dir results/quickstart/pairs_review --check-inputs
```

**决定表**　[输入契约](../schemas/pair_review_input_row.schema.json)接受带表头的 UTF-8 TSV 或 CSV。
以下七列均须出现，列顺序可变，每个候选最多一条决定。表头下无数据表示未提供任何决定。

| 列 | 填写方式 |
|---|---|
| `pair_id` | 从提名表复制，未知 ID 或重复行均拒绝 |
| `candidate_pairs_sha256` | 从本次 `pairs_audit.json` 同名字段复制，所有行共用。候选表变化时先复核已有决定的适用性 |
| `decision` | `include`、`exclude` 或 `needs_review`，分别写为 `included`、`excluded` 或 `needs_review` |
| `reason_codes` | 排除或待审至少一个理由码。小写字母开头，可含数字及下划线，多项用英文分号分隔 |
| `rules_version` | 研究者采用的筛选规则版本，必填 |
| `reviewer` | 决定者标识，必填，公开演示使用合成标识 |
| `disease_evidence_refs` | 疾病证据或记录定位，可空。命令保留引用文本，不验证文献结论 |

**复核规则**　程序先检查提名审计、清单、配置和文件哈希，从原交集目录离线重建提名，逐行核对候选、汇总、
未成对行与父阶段。即使候选表和审计哈希一起被修改，重建结果不一致也会拒绝。
缺结构的候选保留 `not_applicable`，决定表须省略这些行。缺经核验的提交、未映射或映射冲突时，
只允许排除或待审。多蛋白记录分别决定，保留歧义标记。缺决定的适用候选保持 `needs_review` 和空决定 ID。

**决定 ID**　对七个字段去除首尾空白，理由码按集合去重并排序。以键排序、无额外空格、保留 Unicode 的
JSON 对象编码为 UTF-8，取 SHA-256 前 12 位小写十六进制加前缀 `PDEC-`。同一候选表和相同决定重排后 ID 不变。
决定者、规则、证据或候选表哈希变化都会影响 ID。历史记录应留在原目录。

**输出与状态**　默认新建同级 `pairs_review/`，用 `--out DIR` 指定其他新目录。已有路径拒绝覆盖。

- `reviewed_pairs.tsv` 沿用 28 列契约和提名顺序，保留全部候选与原始证据。显式决定写入 `decision_source=recorded` 和 `decision_ref`。
- [`pairs_review_audit.json`](../schemas/pairs_review_audit.schema.json) 记录已决定和未决定数量、各状态计数、父阶段及候选表、决定表、结果表哈希。已记录的待审决定仍计入待审。
- `run_manifest.json` 记录命令、环境及包括上游输入在内的文件哈希。`--check-inputs` 检查输入，结果表校验值见审计。
- 完整运行返回 0，包括零候选或全部不适用。仍有待审项时写出 `partial` 并返回 3。部分提名默认拒绝，显式
  `--allow-partial` 后写出 `partial_override` 并返回 3，待审数量另见汇总。录入错误、哈希漂移、父链不符返回 2，拒绝写出。

## 3. 结构与准备记录

受体与序列事实只来自显式获取步骤冻结的记录（`rnp acquire`，见 [ADR-0005](adr/0005-structure-acquisition-boundary.md)，已实现，属 v0.2.0）；准备与对接不联网。

获取记录的 JSON Schema（由 `rnp acquire` 写出）：[`schemas/acquisition_record.schema.json`](../schemas/acquisition_record.schema.json)。

receptor 记录来源 ID/版本/下载时间/哈希、目标序列与链映射、突变/缺失、
构建体/组装状态、口袋局部质量、实验分辨率等适用指标、替代构象、保留/移除成分和理由。
PDB 共晶来源不自动代表适用；原蛋白与所研究物种/位点必须对应。
水、金属和辅因子按局部作用决定；不能统一去水或补造缺失口袋。

ligand 记录原/标准化结构、准备 pH/状态依据、工具/规则版本、显式氢、立体、3D、
状态与 conformer ID、原子对应和输出哈希。保存可核验 SDF 与 PDBQT 的映射。
注册标准化和对接微状态准备分别进行；不强制把所有化合物中性化。

盒子记录 center_x/y/z、size_x/y/z、Å 单位、位点残基的 chain/编号/insertion code、
计算算法和 padding 定义。验证最大目标配体的容纳、旋转/移动与对照采样，不写死通用尺寸。
对接位点选择可以基于天然配体、文献或口袋检测，但证据类型必须注明。

### 3.1 M2 首切片：受体记录与残基映射契约

截至 2026-12-24，M2 首切片实现了受体记录与残基映射行的 Schema、`rnp.receptors` 库和回归测试；
库本身不写文件，命令层负责阶段输出，受体检查与 G10 决定分开记录。一个受体是“一个 PDB 条目 + 一条 label 链（一个实体实例）+ 一个目标
UniProt 序列”，对某个候选对评估：`receptor_id` 是 `REC-` 加 SHA-256（`pdb_id`、`entity_id`、`label_asym_id`、
`target_uniprot` 以 U+001F 连接）前 12 位；不含 `pair_id`，同一链被多个候选对共用时 ID 不变。

Schema：[`schemas/receptor_record.schema.json`](../schemas/receptor_record.schema.json)（一条受体一个对象）与
[`schemas/residue_map_row.schema.json`](../schemas/residue_map_row.schema.json)（`residue_map.tsv` 行 Schema，14 列，
`properties` 顺序即列顺序）。契约测试 `tests/unit/test_receptor_schemas.py`；库测试
`tests/unit/test_receptors_mapping.py`、`test_receptors_assess.py`、`test_receptors_frozen.py`。

**输入只来自冻结文件。** 库只读 `rnp acquire` 写出的完整获取目录：先按 `acquisition_record.json` 复核四个文件的
大小与 SHA-256（改动、截断、缺失或多出文件一律拒绝），再核对 mmCIF 块名、UniProt 登录号与 RCSB 记录的
`rcsb_id`。未完成（`failed`/`partial`）的获取目录、缺失的条目、描述别的条目或登录号的冻结记录都拒绝；
不修补、不重下，也不联网。受体记录记下 `acquisition_id`、获取记录本身的 SHA-256 以及四个冻结文件的相对路径与
SHA-256。

**事实与声明分开。** 由冻结序列和坐标派生的事实放在 `alignment` 与 `observation`；服务声明的内容放在
`declarations`（来源 `mmcif` 和 `rcsb` 各一条），逐项在 `checks` 比较。`issue_codes` 是封闭词表，`notes` 说明具体位置。
派生内容：实体序列（`_entity_poly_seq` 的 `mon_id`；修饰残基用 `_entity_poly` 的规范单字母码，两者冲突拒绝）、
作者编号与插入码（`_pdbx_poly_seq_scheme`，并与 `_atom_site` 交叉核对）、观测状态（至少一个占据度大于 0 的原子；
零占据度不算观测）、未观测区间、替代构象残基数、同实体的全部拷贝、组装体、非水非聚合物配体、实验方法/分辨率/
日期、UniProt 序列与物种。链按请求的作者链号查找：找不到时明确拒绝并列出条目中的蛋白链（不换链），
一个作者链号对应多条 label 链时也拒绝。

**M2.1.1 坐标核验。** 以 `_atom_site.label_comp_id` 对照同一链、同一实体位置的 `mon_id`，包括修饰残基原名。
组分缺失或矛盾时拒绝映射。占据度为 `?` 或 `.` 时该原子不提供观测证据，同一残基仍可由其他有限正占据度
原子证明已观测。非法文本、负值和非有限值报错。编号表中 `auth_seq_num` 与 `pdb_seq_num` 至少有一项可用，
同时存在时必须相同。两者均缺失时拒绝该链，不从相邻编号或插入码推算。

**比对。** 一条实体序列对一条参考序列做 Needleman–Wunsch 比对：相同 +2、不同 −2、空位 −1，首尾空位不计分；
得分相同时先取对角，再跳过实体残基；多个终点并列时取行序最前的终点。结果对每个实体残基给出一个参考位置或空。
`alignment` 记录最大连续配对段、替换、未配对实体残基段（按相对首尾配对的位置记 `n_terminal`/`internal`/`c_terminal`）
以及参考序列中构建体没有的位置段。残基从不补造：残基映射对实体序列每个残基恰好一行（`match`、`substitution` 或
`entity_only`），没有参考位置就没有 UniProt 列值；仅参考序列才有的位置不产生行，只出现在 `uniprot_absent`。

**长删除后的保守尾段恢复（`v0.4.0-receptor-check.3`）。** 先保留上述线性空位比对作为基线，基线本身不被改写。
仅当基线留下至少 24 个实体残基的未配对尾段，且候选位于至少 40 个未配对参考残基之后时，才尝试恢复。候选须是
不短于 24 个实体残基的单调对角配对区段，标准氨基酸一致率至少 80%，并含一个在实体和参考序列中都只出现一次的
精确 8 残基锚点；非标准字母不计为一致或锚点。只有一个得分最高且带唯一锚点的候选时记 `recovered`，并且只填回
基线原本为空的后缀位置，前缀不变。得分并列或缺少唯一锚点时记 `ambiguous` 并保留基线；没有候选时记 `baseline`。
`construct_review` 保存 `alignment_status` 和 `baseline_segments`。

**比对的边界。** 基线仍是单一共线比对且使用线性空位罚分。长删除后的尾段恢复只适用于上述受限情形，不用于常规
重比对，也不证明缺失或恢复出的对应关系为真。重复序列、低复杂度区段或重排可能产生满足阈值的错误候选，因此
`recovered` 仍须逐项对照冻结声明、突变数和功能位点；`ambiguous`、声明不一致或其他未解决风险会进入
`unresolved` 并阻止纳入。异构体靶点
（如 `P00918-2`）按 UniProt `Alternative sequence` 特征唯一重建异构体序列后比对；记录不能唯一描述该异构体时拒绝。
只有唯一的 `Displayed` 描述且无编辑特征时可直接沿用经典序列。其他异构体必须有可解析的特征列表，
每个特征唯一、区间明确且不重叠，`originalSequence` 须与经典序列相应片段一致。mmCIF 与 RCSB 的显式声明
相互冲突时优先记 `differs` 和 `isoform_mismatch`，在 `notes` 中列出两方声明。
声明无冲突且以经典序列为目标时，若已声明的异构体改动不落入构建体覆盖的参考位置则记 `consistent` 并加注，
否则记 `differs`。

**检查项。** `species` 比较候选对物种与 UniProt 学名及可用的 `taxonId`（人 9606、小鼠 10090）。
分类号缺失时仅核对学名，非法分类号报错，学名或分类号与候选物种冲突时记 `mismatch` 并转 `not_applicable`。
`target` 汇总两个来源声明的登录号（`declared`/`undeclared`/
`mismatch`/`conflict`，两来源不一致记 `declared_accessions_conflict`）；`isoform`、`source_organism`、`sequence`
（RCSB 实体序列对 mmCIF 序列）、`alignment`（声明区域对派生配对）、`mutation_count`（按来源分类后比较工程突变数并核对差异身份）、
`numbering`（RCSB 作者编号映射对 mmCIF 作者编号与插入码）、`observation`（`_pdbx_unobs_or_zero_occ_residues`
对坐标派生的未观测集合，条款缺失记 `undeclared`）；`site` 按作者编号与插入码查找研究者声明的位点残基，记录
`observed`/`unobserved`/`not_in_chain` 及名称是否相符，缺失的残基不会被加入链或残基映射表，未声明位点记
`not_declared`，它不是一个通过。

**差异分类。** 按链选择 `_struct_ref_seq_dif`，保留 details、实体和参考位置及残基名。相同记录去重。
mmCIF 只有明确标为 ENGINEERED MUTATION 的记录计入工程突变数。conflict 和 variant 单列，
三类注释均对照派生替换的位置及残基身份。数量相同但位置或身份不符仍记 differs。
比对有争议时计数不可完整比较，记 undeclared 并保留阻断原因。未分类记录不得自动放行。
详见 [wwPDB 字典](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_struct_ref_seq_dif.details.html)。

**构建体风险。** `construct_review` 保存比对方式、基线配对段、分类后的构建体差异、`sequence_conflict` 计数、
功能位点替换和未解决原因。与 UniProt `Active site`、`Binding site` 或 `Site` 精确坐标相交的替换列入
`functional_substitutions`；未解释替换可触发计数不符。歧义或争议比对、未分类差异、计数不可比时的未解释替换及存在替换但无法精确解释的功能坐标列入
`unresolved`。已分类的 `sequence_conflict` 与这些阻止项分开处理：研究者须在 G10 纳入证据中作出专项评估，
而 `unresolved` 与功能位点替换会阻止纳入。

**状态与决定。** 库只报告，不准入：未记录决定时状态为 `needs_review`；物种或目标不符（`species_mismatch`、
`target_mismatch`）时为 `not_applicable`。`included`/`excluded` 只能来自另行记录的 G10 决定（`RDEC-` 决定引用、
规则版本、评审者与理由码）；M2.2 关联候选对评审表，受体决定由 M2.3 记录。

### 3.2 M2.2 受体检查命令

在同一配置下提供 M1.3 评审目录、完整的 `rnp acquire` 目录和研究者指定的[请求表](../examples/quickstart/receptor_requests.tsv)。
以下命令假定已填写请求表，路径按本地运行目录调整。

```sh
uv run rnp receptors check --config run.yaml --review results/run1/pairs_review --acquisition frozen/run1 --requests receptor_requests.tsv
uv run rnp manifest --run-dir results/run1/receptors --check-inputs
```

请求表支持 UTF-8 TSV/CSV，每行指定一个候选对的一条作者链，列名见[请求行 Schema](../schemas/receptor_request_row.schema.json)。

| 列 | 填写方式 |
|---|---|
| `pair_id` | 取自评审表的 `included` 行。物种和 UniProt（含异构体后缀）来自经复核的上游，不接受请求表覆盖。 |
| `reviewed_pairs_sha256` | 从对应 `pairs_review_audit.json` 复制该值，将请求绑定到整张评审表的原始字节。评审变化后须重新核对请求。 |
| `pdb_id` | 冻结目录中的四字符 PDB ID，异构体按基础登录号查找冻结记录。 |
| `chain` | 作者链号，区分大小写。同一候选可指定多个条目或链，同一组合只允许一行。 |
| `site_residues` | 可留空。按作者编号填写，允许插入码和三字母残基名，例如 `104:GLU;109A:LEU;111`。示例仅说明格式。 |

命令先比对评审审计、Manifest、配置、父阶段和输入文件哈希，重放提名与决定，逐行比对评审结果。
即使改写评审表后重算了审计中的哈希，内容仍须与原始证据和决定一致。只检查显式请求的已纳入候选。
没有纳入候选时可提交只有表头的请求表，仍核验冻结目录并输出空记录与带表头的映射表。
有纳入候选时至少请求一条链。其余已纳入候选列在 `unrequested_included_pairs`，其他状态及依据保留在父表。

默认在评审目录同级新建 `receptors/`，可用 `--out` 指定其他新目录，禁止写入冻结目录内部。

- `receptor_records.jsonl` 每行符合 §3.1 的单条记录 Schema，按候选对、PDB、链和目标排序。
- `residue_map.tsv` 使用 §3.1 的 14 列顺序，按 `pair_id` 和 `receptor_id` 关联受体记录。
- [`receptors_audit.json`](../schemas/receptors_audit.schema.json) 记录评审统计、检查规则版本 `v0.4.0-receptor-check.3`、检查项、问题码、位点与映射行数，以及请求、评审表、获取记录和两份输出的 SHA-256。
- `run_manifest.json` 登记评审父阶段、请求、评审证据链、获取记录和全部冻结文件。发布目录前再次核对输入。

退出码 0 表示本次请求检查完成，记录仍为 `needs_review` 或 `not_applicable`。上游评审不完整时默认拒绝，
显式 `--allow-partial` 才可继续并记录 `partial_override`、返回 3。该选项不能绕过哈希核验、纳入条件或完整冻结要求。
输入错误返回 2，不发布结果目录。该阶段离线运行，不选择受体、不批准 G10、不执行对接。

### 3.3 M2.3 G10 受体评审命令

使用研究者提供的[决定表](../examples/quickstart/receptor_decisions.tsv)，列名与格式见[行契约](../schemas/receptor_review_input_row.schema.json)。
从对应检查目录的 `receptor_records.jsonl` 获取 ID，从 `receptors_audit.json` 获取两个输出哈希。
同一受体可以对应多个候选，评审键为 `(pair_id, receptor_id)`，每个组合至多一行。

```sh
uv run rnp receptors review --config run.yaml --receptors results/run1/receptors --decisions receptor_decisions.tsv
uv run rnp manifest --run-dir results/run1/receptors_review --check-inputs
```

| 字段 | 评审要求 |
|---|---|
| `pair_id`、`receptor_id` | 必须同时对应同一条已检查记录，`not_applicable` 不接受人工覆盖。 |
| `receptor_records_sha256`、`residue_map_sha256` | 分别绑定完整 JSONL 与 TSV。快照变化后须重新评审。 |
| `decision`、`reason_codes` | `include`、`exclude`、`needs_review`。后两者须提供小写理由码，多个用分号分隔。 |
| `rules_version`、`reviewer` | 人工规则版本和评审者，均必填。 |
| `assembly_id`、`pocket_id` | 纳入时指定实际组装体和研究者标识的口袋。位点沿用检查请求，不能在评审时替换。 |
| `site_evidence_type`、`site_evidence_refs`、`local_quality_refs` | 纳入时注明 `native_ligand`、`literature` 或 `pocket_detection`，并提供位点依据和局部质量复核依据。引用不得是明显占位文本，不设任意长度门槛。 |
| `control_comp_id`、`control_label_asym_id` | 选择原条目内的非聚合物组分及唯一 label 链实例。此处使用配体 label 链号，区别于 M2.2 请求中的蛋白作者链号。常见添加剂（如 `EDO`、`AKR`、`B3P`、`GOL`、`SO4` 等）不能充当原位对照。 |
| `control_kind`、`control_role`、`control_rationale` | 纳入仅支持评审者确认的 `noncovalent_small_molecule` 和 `control_role=native_reference`，且必须说明作为该靶点、位点对照的理由；理由不得是明显占位文本，不设任意长度门槛。其他情形可填 `control_role` 为 `additive`、`other` 或空，并排除或待审。 |
| `evidence_file`、`evidence_sha256` | 纳入时必填；非纳入决定若填写亦须成对提供并同样核验。`evidence_file` 是相对决定表所在目录的本地证据 JSON 路径；`evidence_sha256` 是该文件字节的小写 SHA-256。 |
| `clash_min_angstrom`、`contact_max_angstrom` | 由评审者按规则提供重原子距离下限和接触上限，单位 Å，满足 0 < 下限 < 上限。无默认科学阈值。 |

**纳入证据文件（M2.3.2 / g10-local-3）。** 纳入决定还须绑定一份本地证据文件，其 JSON 契约见
[`schemas/receptor_evidence.schema.json`](../schemas/receptor_evidence.schema.json)。文件须是决定表所在目录内的常规 UTF-8 JSON 文件，路径中的任何已有组件和最终文件均不得是符号链接；
文件不得含重复键，`evidence_file` 按该目录解析，`evidence_sha256` 与文件字节核对。证据文件中的
`pair_id`、`receptor_id`、`receptor_records_sha256`、`residue_map_sha256`、`assembly_id`、`pocket_id`、
`control_comp_id`、`control_label_asym_id`、`control_role`、`site_evidence_refs`、`local_quality_refs` 与
`control_rationale` 必须与同一条决定完全相同。文件另须提供 `site_assessment`、`local_quality_assessment` 和
`control_assessment` 三段互不相同、非占位且能说明对应判断的文字。

若对应受体记录的 `construct_review.conflict_count > 0`，即存在已分类为 `sequence_conflict` 的差异，纳入证据还必须
提供 `sequence_conflict_assessment`，说明这些已定位冲突对所选构建体和位点判断的影响。该字段须非空、不是明显
占位文字，且不得与上述三段评估相同；未发现已标注序列冲突时可不填。

引用字段、对照理由和三段评估文字拒绝明显占位值（如仅写 `test`、`diagnostic only`、`n/a`、`synthetic` 等），
不以任意字符长度作为通过条件。该核验只检查证据文件是否存在、可解析、哈希和字段绑定一致以及文字不是明显占位，
包括 `sequence_conflict_assessment` 在内都不独立核实文献或数据库引用内容、评估结论的科学正确性，也不把记录在案等同于真实证据成立。决定表中的引用和对照理由
（若填写）始终须通过明显占位检查；纳入决定必须同时提供三段评估文字。

用法示例（`evidence_file` 相对决定表所在目录解析，不相对当前工作目录）：

```text
decisions/
├── receptor_decisions.tsv        # evidence_file=evidence/PAIR-000000000001.json
└── evidence/
    └── PAIR-000000000001.json
```

```sh
uv run rnp receptors review --config run.yaml --receptors results/run1/receptors --decisions decisions/receptor_decisions.tsv
```

**规则版本与复核顺序。** 当前检查规则版本为 `v0.4.0-receptor-check.3`。命令先核对检查审计中的
`summary.rules_version`。历史规则版本（如 `v0.4.0-receptor-check.2`）会在重放前以退出码 2 拒绝，不重写或在原位
重放旧检查目录，也不发布评审目录。原历史目录保持不变；请按当前规则把 `rnp receptors check` 重跑到新的 `--out`
目录，再对新目录运行 `rnp receptors review`。

对当前规则目录，先核对检查阶段的配置、审计、Manifest、父阶段、所有输入及两个输出哈希，再从原评审、请求和完整
冻结目录重放 M2.2。按原格式重新序列化并对比两份 SHA-256，防止仅改表并重算哈希。纳入决定须提供上表全部证据
并核验本地证据文件，随后执行 `g10-local-3` 检查（`rnp.receptors.quality.VERSION`；`verify_local` 函数签名不变）。

1. **来源、位点与构建体风险。** 目标已声明，异构体一致，来源物种、实体序列、比对、突变数、编号与观测核对无明确冲突。
   当前支持有分辨率记录的 X 射线结构。每个声明的位点残基必须已观测、名称一致且在映射中为 `match`。
   按标准 20 种氨基酸逐一核对主链和侧链重原子，允许末端 OXT，不补造缺失原子。`construct_review.unresolved`
   中的任一原因以及落在 UniProt `Active site`、`Binding site` 或 `Site` 精确坐标内的替换均阻止纳入，并在坐标
   检查前记 `geometry_status=not_run`。已分类的 `sequence_conflict` 由 `sequence_conflict_assessment` 单独评估，
   不替代上述阻止项，也不由几何核验自动判定其科学影响。
2. **坐标与组装体。** 仅处理同一组装体中共享单个刚体操作的蛋白链与配体实例，不展开对称拷贝。
   位点和配体要求有限坐标、满占据度和明确的单一构象。多模型、未解决的替代构象、重复原子、缺失或重合坐标阻止纳入。
   核验结果以 `geometry_status` 区分是否进入坐标检查：未进入坐标检查时为 `not_run`，此时
   `site_heavy_atoms` 与 `control_heavy_atoms` 为 `null`；一旦进入坐标检查即记 `inspected`，即使后续发现缺失原子、替代构象或碰撞而阻止纳入。
3. **原位对照。** 核对 RCSB 非聚合物标识与 mmCIF 配体组分、链、作者编号、非聚合物类型及分子式的重元素计数。
   要求含碳，排除水、单原子离子、明确的共价或金属连接以及常见添加剂（至少包括 `EDO`、`AKR`、`B3P`、`GOL`、`SO4` 等；
   完整名单见 `rnp.receptors.quality.ADDITIVES`）。
   结构中只有配体名称不足以判为可用。
4. **局部几何。** 位点与对照的最近重原子距离必须落入指定闭区间。检查位点残基间、位点与周围组装体、对照与周围组装体的重原子距离下限。
   不对同一残基内的键及相邻残基间的肽键 C–N 应用该碰撞判据。接触集合覆盖受体链内全部非氢且占据度大于 0 的原子，并纳入全部替代构象：
   距对照不超过 `contact_max_angstrom` 的实体残基按 `seq_id` 排序去重记入 `contact_seq_ids`，其中未在本次声明位点内的残基记入
   `omitted_seq_ids`；不得只检查声明位点或只取首个构象。存在遗漏的同链接触残基时阻止纳入。两条列表均使用实体 `seq_id` 整数，无法取得时为空数组。

**证据边界与剩余风险。** 局部检查只覆盖声明的位点和已冻结的坐标。命令核验本地证据文件的可读性、哈希、字段绑定
与非占位文字，无法独立核实引用内容、序列冲突评估是否充分、其他评估是否科学正确、电子密度、未声明缺环、配体键级
与立体化学、宏环分类或生物学相关性。长删除后的尾段恢复是保守启发式规则，重复、低复杂度或重排序列仍可能造成
误配；研究者应核对 `baseline_segments`、恢复后配对、替换和功能位点。评审者还需核对这些事项以及水、金属和
辅因子的局部作用。
证据不足时记录 `needs_review` 或 `exclude`。通过只允许进入后续准备评估，不代表回对接通过、结合或药效已得到验证。

**输出。** 默认在同级新建 `receptors_review/`，可用 `--out` 另选新目录。原检查文件保持不变。

- `reviewed_receptors.jsonl` 保留全部受体事实，按原顺序写出。决定引用为 `RDEC-` 加核验版本与规范化决定（含两个哈希）的 SHA-256 前 12 位。
- [`receptors_review_audit.json`](../schemas/receptors_review_audit.schema.json) 保存决定原义、规则版本、局部检查结论、问题明细、
  `geometry_status`、可为空的原子数、`contact_seq_ids`、`omitted_seq_ids`、距离、证据文件绑定及输入输出哈希，
  并记录 `verification_version=g10-local-3`。
  用 `decision_ref` 关联记录。缺少检查参数的排除或待审决定记为 `not_assessed`，不计作通过。
  此时 `geometry_status=not_run`、原子数为 `null`，两条 `seq_id` 列表为空。`inspected` 的阻止记录仍保留已检查到的原子数。
- `run_manifest.json` 登记检查父阶段、两份结果、决定表、已核验的本地证据文件及递归输入。发布前再次核验输入。缺失决定不改变原状态。

仍有待审记录时为 `partial`、退出 3。上游部分结果须显式 `--allow-partial`，状态传播为 `partial_override`、退出 3。
所有已检查记录均有明确处理或不适用时退出 0，仍须按记录逐条判断。冲突的纳入决定、重复键、历史规则版本或哈希不符退出 2，不发布结果目录。
检查阶段未请求的候选仍可在父审计查阅，不能据此视作已完成评审。

### 3.4 M3.1 协议与准入复核

开发树提供两个独立的离线检查。G10 回答哪些组合获准进入准备评估，G11 由研究者决定如何准备、采样和判定结果。
检查协议不修改 G10 决定，检查 G10 也不会生成协议。两项库检查均不生成任务。合成命令见 [§3.21](#321-m36-合成准备命令)。
2026-12-26 的独立一致性审查发现九处缺口后，开发树按 M3.1.1 加固了下列契约；问题清单、修复范围和验收记录见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。

| Schema | 用途 |
|---|---|
| [docking_protocol](../schemas/docking_protocol.schema.json) | 显式提供的版本化协议。内容校验和标识派生见下文 |
| [dock_receptor_preparation](../schemas/dock_receptor_preparation.schema.json) | 组装体链实例、组分取舍、残基处置、质子化和受体文件 |
| [dock_ligand_preparation](../schemas/dock_ligand_preparation.schema.json) | 登记候选或冻结对照的配体状态、立体和电荷检查、构象、SDF 与 PDBQT；M3.2 库在内存中生成中间记录（`ligand_pdbqt` 为 `null`），M3.3.6 整合填入 PDBQT 引用并按完整契约给出 `prepared`/`blocked` 最终记录 |
| [dock_atom_mapping](../schemas/dock_atom_mapping.schema.json) | 来源原子、SDF 与 PDBQT 的映射及合并氢 |
| [dock_pdbqt_rebuild](../schemas/dock_pdbqt_rebuild.schema.json) | 仅从 PDBQT 字节及其 REMARK 独立重建配体分子的报告：重建成功、失败与信息不足三种结果（见 3.10） |
| [dock_cross_check](../schemas/dock_cross_check.schema.json) | 来源结构、SDF、PDBQT、原子映射与独立重建的七项互证报告：逐项判定、原因码、差异与证据（见 3.11） |
| [dock_box](../schemas/dock_box.schema.json) | 位点依据、中心、尺寸、超限摘要与配体容纳检查 |
| [dock_task](../schemas/dock_task.schema.json) | 准备任务、生效采样预算、提醒及阻止原因 |
| [dock_prepare_audit](../schemas/dock_prepare_audit.schema.json) | 阶段来源、输入输出摘要和任务状态 |

**协议输入。** `rnp.docking.load_protocol(path)` 读取严格 UTF-8 JSON，拒绝重复键、非有限值、不能精确表示的数及协议错误，返回不含派生字段的字典。
`validate_protocol(document)` 和 `protocol_id(document)` 都先校验，再返回同一个标识，文件加载与直接传入字典使用同一套数值规则。协议不可自带 `protocol_id`。
标识为 `PROT-` 加 64 位小写 SHA-256，摘要输入为整个协议（含版本、变更理由、确认来源和全部规则引用）经
`json.dumps(document, ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":"))` 编码的 UTF-8 字节。
文件排版与对象键顺序不会影响标识，数组顺序保留。原文件哈希单独记录。

**数值规则。** 带小数或指数的数先按精确十进制解析，只有恰好等于它所对应的 64 位浮点数时才接受；溢出、下溢为 0 和有精度损失的写法（如 `14.0000000000000001`、`1e-400`、`0.12500000000000000001`）均被拒绝并指出字段，范围与整数性检查不会被舍入绕过。
接受后按最短表示写入规范 JSON，`0.125`、`0.1250` 与 `1.25e-1` 是同一个值；整数 `2` 与小数 `2.0` 仍是不同的协议文档，不做整数与浮点之间的归一化。
协议 `preparation.ligand.embedding_seeds` 的元素只接受 JSON 整数写法；浮点写法（包括数值恰为整数的 `101.0`）与科学计数法（包括等值的 `1.01e2`）均拒绝并定位字段，直接传入协议字典时也拒绝对应的浮点值。
直接传入协议字典时只接受 JSON 整数和有限浮点数，`Decimal` 等其他数值类型被拒绝。`rnp.docking.check_links` 接收准备记录字典时，还须对每条记录调用 `rnp.strict_json.number_problems`，在 Schema 与关联检查之前按字段路径拒绝非有限浮点数、其他非 JSON 数值类型和非字符串对象键。该规则（`rnp.strict_json`）由协议、顶层与父阶段的 Manifest 和审计共用，并用于准备记录字典。
Schema 的 `pattern` 按完整字符串匹配，标识符末尾的换行不再被接受。

协议必须显式给出准备策略、工具版本、按位点依据区分的盒子规则、采样预算、排序判据、容差、QC 与汇总规则。
嵌入 seed 数须与构象数一致，两个 seed 列表分别去重，采样 seed 限为正整数以避免自动选种。前 k 个姿势不能超过声明的输出数。必需 QC 和 top-1 判据必须排在最佳采样姿势及评分之前，汇总优先级中通过排在最后。

**规则绑定。** 含义依赖协议之外内容的策略，必须在协议中绑定该内容：`rule_reference` 记录规则集、模型、模板映射或显式决定记录的 `rule_id`、`rule_version` 和 `content_sha256`。自描述的策略（`preserve_registered`、`block`、`remove_all`、`retain_all`、`highest_occupancy`、`first_altloc` 等）对应的引用字段为 `null`。

| 策略字段 | 绑定字段 | 引用须非空的条件 |
|---|---|---|
| `preparation.ligand.protonation_policy` | `protonation_rule` | `explicit_ph_model` 或 `explicit_rule_set` |
| `preparation.ligand.tautomer_policy` | `tautomer_rule` | `enumerate_explicit` |
| `preparation.ligand.fragment_policy` | `fragment_selection_rule` | `select_explicit_fragment` |
| `preparation.ligand.charge_difference_policy` | `charge_difference_rule` | `allow_declared_difference` |
| `preparation.receptor` 的水、金属、辅因子、其他配体策略 | `component_rules` 中对应的一项 | `explicit_per_component` |
| `preparation.receptor.alternate_location_policy` | `alternate_location_rule` | `explicit_per_residue` |
| `preparation.receptor.missing_atom_policy` | `missing_atom_rule` | `explicit_deletion_only` |
| `preparation.receptor.protonation_policy` | `protonation_rule` | 始终：`explicit_per_residue` 与 `locked_template_map` 都依赖外部内容 |
| `preparation.receptor.modified_residue_policy` | `modified_residue_rule` | `explicit_template_only` |

规则引用属于协议内容，所绑定规则的标识、版本或内容哈希变化都会改变 `protocol_id`。所引用的记录是否存在、哈希是否相符，留待准备运行时检查。
这些检查不核实确认来源的真实性，也不授权真实准备。`synthetic_fixture` 仅用于合成测试。

**盒子限制与生效预算。** `max_side_angstrom` 是研究者确认的单边硬上限，超过它在任何策略下都阻止任务。
`advisory_threshold_angstrom` 是项目既定的 30 Å 提醒（依据见“已知的外部约束”），不是 G11 取值，协议须原样写出。
超过提醒的边按 `oversize_policy` 处理：`block_over_threshold` 阻止任务；`increase_exhaustiveness` 按 `oversize_exhaustiveness_multiplier` 和 `oversize_exhaustiveness_rounding`（`ceiling` 或 `floor`）提高采样。
`oversize_budget(protocol, largest_side_angstrom)` 以精确十进制算术给出一条边长的结论：`box_exceeds_max_side`、`box_oversize_blocked`，或生效的 exhaustiveness 与提醒 `box_side_over_advisory`。`floor` 下取整后不增加的倍率被拒绝。
每个盒子算法还须声明 `padding_definition`，目前只有 `expand_each_face_by_padding`，即基准包围盒的各面向外扩 padding；这是“加 padding 的包围盒”的结构定义。
盒子记录的 `oversize` 记下提醒阈值、硬上限、最大边长和是否超过提醒，任务记录的 `sampling_budget` 记下基础与生效预算。超过提醒但允许准备的任务把提醒写入 `notices`，与阻断性的 `reason_codes` 分开。

**配体身份与残基定位。** 任务、配体准备、原子映射和搜索盒容纳检查共用 `ligand_source`：候选配体是 `registered_structure`，即登记的 `STR…` 标识；共晶对照是 `frozen_control`，即 PDB 条目、`control_comp_id`、`control_label_asym_id` 和冻结 mmCIF 的 SHA-256。
`candidate` 任务与 `native_reference` 任务各用一种来源，不能互换，对照不借用登记结构标识。这里只记录对照来自哪里，其化学结构取自何处仍由研究者确认（G11 Q5）。
受体准备记录中的替代构象、缺原子残基、非标准残基和质子化赋值四组残基行，都以 `label_asym_id` 加 `entity_seq_id` 定位，与 M2 残基映射一致；链实例须属于保留链，同一列表内定位唯一，冲突处置由后续运行期检查拒绝。
冻结结构文件以 `file` 引用，相对于获取目录，与 M2 受体记录相同；准备输出以 `path` 引用，相对于准备目录。

**G10 输入。** `rnp.docking.inspect_g10(config, review_dir)` 接受运行配置或其路径及 §3.3 评审目录。
复核清单、父阶段链及冻结输入，重放检查与评审，比较决定、证据、统计和受体输出。结果的 `status` 保留阶段状态；
`admitted` 列出已纳入的组合及位点和对照，`rejected` 保留其他组合的原状态及理由。
以 `result.require_included(pair_id, receptor_id)` 查询完整组合键，未准入或未知组合均报错。返回值是检查时的快照。
默认只接受完整评审；显式 `allow_partial=True` 可查看仍有待审记录的评审，不把待审转为纳入。拒绝 `partial_override` 和不完整的上游检查。
即使已纳入，也不自动选择 G11 体系。
父阶段的 Manifest 和审计与顶层记录使用同一严格解码器：相关哈希即使已同步更新，重复键、非有限或不精确的数和非法 UTF-8 仍被拒绝。
传入 `RunConfig` 对象时会从其路径重新加载，并比较路径、原始字节和解析结果；内存中被修改过的对象被拒绝。

**跨记录关联检查。** `rnp.docking.check_links(protocol, records)` 只读地比较一组准备记录：先校验协议和每条记录自身的 Schema，再核对它们声称描述同一对象时是否一致，全部问题汇总后按排序一次报出。
`records` 以 Schema 名为键，可只给其中几种；缺省的类别视为空。`RECORD_SCHEMAS` 保持五种制备记录类别不变；M3.3.6 起 `check_links` 另接受可选的 `dock_pdbqt_rebuild` 与 `dock_cross_check` 两个证据报告类别（当时共 7 类，M3.4.7 扩至 13 类，M3.5 加入搜索盒证据后 `LINK_RECORD_SCHEMAS` 共 14 类，见 §3.19–3.20）。只给原五种时行为与 M3.3.5.1 相同。检查的关系如下。

| 关系 | 检查内容 |
|---|---|
| 协议 | 每条记录的 `protocol_id` 等于协议派生的标识 |
| 受体 | `(receptor_id, assembly_id)` 唯一；保留链唯一；四组残基行的链属于保留链，`(label_asym_id, entity_seq_id)` 在列表内唯一 |
| 配体 | 配体键唯一；协议 `preparation.ligand.embedding_seeds` 与非空记录 `embedding_seed` 统一只接受整数写法，拒绝浮点写法（含 `101.0`）和科学计数法（含等值的 `1.01e2`）；嵌入 seed 与力场参数取自协议，seed 非空时按记录的 seed 与嵌入参数重新推导 `conformer_id` 并核对（缺嵌入参数即在 `embedding_parameters` 拒绝）；是否声明电荷差异与协议一致，`net_charge` 与参照电荷任一侧为 `null` 时免比较，其余按数值比较——登记候选用 `source_structure.net_charge`，冻结对照用 `native_control.component_net_charge`；未声明的数值差异只在带 `net_charge_mismatch` 的 `blocked` 记录上接受，否则在 `net_charge` 拒绝；冻结对照能对应到某条受体记录的同哈希结构文件和原位对照组分 |
| 原子映射 | 映射键唯一且对应唯一一条配体记录；SDF 与 PDBQT 的路径和哈希等于配体记录的输出；M3.3.3 起每行恰有五类角色之一（`heavy`、`retained_polar_hydrogen`、`retained_nonpolar_hydrogen`、`merged_polar_hydrogen`、`merged_nonpolar_hydrogen`），对 `prepared` 映射，`atom_counts` 须与 `mappings` 的行、`role` 和索引集合一致：`source_heavy_atoms` 对应来源 heavy 索引数，`sdf_atoms` 对应映射行与 SDF 索引数，`sdf_heavy_atoms` 只计 `role=heavy` 行，`pdbqt_atoms` 对应去重后的 PDBQT 索引数，`pdbqt_heavy_atoms` 只计 heavy 行，`pdbqt_polar_hydrogens`、`pdbqt_nonpolar_hydrogens` 与 `merged_hydrogens` 分别对应保留极性氢、保留非极性氢与合并氢行；合并氢复用的所有者 PDBQT 索引不重复计数，索引范围和所有者引用须一致；`sdf_to_pdbqt` 正向索引每 SDF 原子一项且等于映射行，`pdbqt_to_sdf` 反向索引每 PDBQT 原子一项，携带角色、SDF 原子与递增的合并氢列表；登记配体的重原子行须用 `idx:<source_atom_index>`，冻结对照的 `source_heavy_atoms` 须等于 `native_control.heavy_atom_count` 且来源氢行不得超过 `native_control.hydrogen_atom_count`。配体与映射均为 `prepared` 时，配体的 `explicit_hydrogen_count` 必须等于 SDF 映射中的氢行数，包括在 PDBQT 中合并的氢；提供互证报告时，映射 `atom_counts` 八项计数与行数还须与互证 `atom_counts_match` 证据逐项一致 |
| 独立重建报告（M3.3.6 可选类别 `dock_pdbqt_rebuild`） | 通过 Schema、`rebuild_record_problems` 内部一致性、协议 RDKit 版本、记录内无重复 `pdbqt_sha256`，并在给了配体记录时匹配至少一条配体的 `outputs.ligand_pdbqt.sha256`；与互证摘要的 `status`、理由码、版本、分子/结构存在标志一致 |
| 七项互证报告（M3.3.6 可选类别 `dock_cross_check`） | 通过 Schema 与 `cross_check_record_problems` 自检；键唯一且恰好对应一条配体与一条映射记录；`protocol_id`、`charge_model` 与坐标声明容差等于协议值；SDF/PDBQT 文件引用与配体 `outputs` 一致且 `rebuild.pdbqt_sha256` 等于 PDBQT 哈希；配到配对重建报告；映射 `reconstruction` 九键等于互证推导值；`passed` 要求配体与映射均 `prepared`，`failed`/`not_evaluable` 要求均 `blocked` 且互证理由码为两者理由码子集；坐标比较原子数与映射 PDBQT 原子数一致 |
| 搜索盒 | `(receptor_id, pocket_id)` 唯一；算法、padding 定义、padding 和余量等于 `site_evidence_type` 对应的协议规则；超限摘要的阈值、上限、最大边长和是否超过提醒与协议及自身尺寸一致；依据原子对应受体的原位对照或保留链；容纳检查引用唯一一条配体记录 |
| 任务 | 任务标识唯一；受体、配体、原子映射和搜索盒各对应唯一一条记录；共晶对照任务的结构文件哈希和对照组分与受体记录一致；采样预算与 `oversize_budget` 对该盒子最大边长的结论一致；`prepared` 任务须以 `(ligand_source, ligand_state_id, conformer_id)` 唯一匹配一条 `prepared` 配体记录、同键原子映射，以及该盒 `ligand_accommodation_checks` 中同键且 `status=within_box` 的唯一检查，所依赖记录也须为 `prepared`；输入文件的路径和哈希等于对应记录的输出 |

通过关联检查只说明记录之间一致，不证明文件存在、内容与哈希相符或准备完成。对 `prepared` 原子映射，`check_links` 核对声明计数、角色、映射行、索引、所有者引用以及（给了互证报告时）与互证证据的跨记录一致；对文件字节的真实核对由 `cross_check_ligand` 与 M3.3.6 整合/重放库（见 3.12）完成，而磁盘文件的读取核对仍属 M3.6。注意 M3.1 规则要求冻结对照配体在同一次 `check_links` 中匹配到受体记录的 `native_control` 行，因此单独只给配体侧四记录调 `check_links` 时，冻结对照会因未提供受体记录而报出该项关联问题（整合库内部自检使用受体无关的共享规则函数，不豁免任何问题）。任务的 `atom_map` 文件没有记录内的对应项，`box_sha256` 对应的实际文件、审计汇总与磁盘文件都留待 M3.6 核验。

后六份 Schema 中的配体准备记录已由 M3.2 库在内存中以中间形态生成，并由 M3.3.6 整合补齐 PDBQT 引用与最终状态（见 3.12）；重建与互证报告由 M3.3.4/M3.3.5 生成并可通过 `check_links` 关联。符合结构契约不能证明文件存在、内容与哈希一致、原子对应正确或准备完成。
M3.2 不写磁盘，由调用者保存返回的字节；M3.3–M3.6 在实际写出前还须执行相应的跨文件检查，并复用上述关联检查。M4 才按执行 seed 分配 `docking_run_id`。科学参数、许可与环境问题见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。

### 3.5 M3.2 配体状态与构象（库）

截至 2026-12-26，M3.2 已在开发树实现，并经独立一致性审查后按 M3.2.1 加固（见本节末），未发布。本切片只有库：`rnp.docking.ligand`（由 `rnp.docking` 导出），以及 `rnp.structures.chem` 的 16 个新工具原语；`rnp.structures.chem` 仍是唯一导入 RDKit 的模块（延迟导入，可选 extra `chem`）。没有新依赖，没有命令，不写磁盘：调用者收到记录和 SD 文件的精确字节。PDBQT（M3.3）、受体与搜索盒（M3.4–M3.5）、`rnp dock prepare` 命令（M3.6）和真实体系准备都不在 M3.2 内。

**API。**

- `resolve_ligand_state(protocol, ligand_source, *, registry=(), frozen_structure=None, selected_fragment_index=None) -> LigandState`：校验协议与 `ligand_source`，检查支持的策略和 RDKit 版本，解析登记记录行或冻结对照组分，决定所有可在嵌入前确定的阻断原因。
- `prepare_conformer(state, protocol, embedding_seed, *, directory="ligands", repeat=1) -> LigandPreparation`：准备一个构象及记录；`prepare_ligand(...)` 依次调用以上两者。
- `conformer_id(ligand_state_id, embedding_parameters, embedding_seed)`：由内容派生构象标识。
- `FrozenStructure(label, content)`：一份冻结 mmCIF 的精确字节与来源标签。
- `LigandPreparation.record/files/molecule/notes` 保存记录、输出字节、分子和说明；`.with_pdbqt(pdbqt)` 在 M3.3 提供 PDBQT 引用后返回通过 Schema 校验的最终记录。
- 输入、协议或登记问题抛出 `InputError` 并指出位置；单个配体的条件返回 `blocked` 记录；所有函数不修改输入。

**身份派生。** `ligand_state_id` 为 `LSTATE-` 加 SHA-256 的前 12 位小写十六进制，摘要输入为
`{derivation: "ligand_state/1", ligand_source, source_structure, state_smiles, selected_fragment_index, protonation_policy, protonation_rule, tautomer_policy, tautomer_rule, net_charge}`
的规范 JSON 字节。`source_structure` 是登记结构快照（冻结对照为 `null`），`state_smiles` 是状态图的标准异构 SMILES；规范 JSON 与 `protocol_id` 使用同一编码
`json.dumps(..., ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":"))`。
`conformer_id` 为 `CONF-` 加 SHA-256 的前 12 位小写十六进制，摘要输入为
`{derivation: "conformer/1", ligand_state_id, embedding_parameters: {force_field_optimize, force_field}, embedding_seed}`
的规范 JSON 字节。描述同一分子的登记候选与冻结对照因来源被哈希而得到不同的状态标识；`stereo_policy` 不参与哈希（它决定阻止还是准备，不决定状态化学），所选片段索引参与哈希。相同 seed 得到相同 `conformer_id` 与逐字节相同的 SDF；不同 seed 得到不同 `conformer_id` 与不同 SDF 字节。

**策略。** 所有策略值取自已校验的协议，没有默认值。拒绝只说明本版不能执行该选项，不等于排除该选项，也不作静默回退。

| 协议字段 | 本版实现 | 显式拒绝（未实现；`InputError` 指出字段和值） |
|---|---|---|
| `protonation_policy` | `preserve_registered` | `explicit_ph_model`、`explicit_rule_set` |
| `tautomer_policy` | `preserve_registered` | `enumerate_explicit` |
| `stereo_policy` | `block_if_unspecified`、`preserve_registered` | — |
| `fragment_policy` | `block`、`select_explicit_fragment`（调用者显式传入从 0 起的 `selected_fragment_index`，核对范围与策略） | — |
| `charge_difference_policy` | `block`、`allow_declared_difference` | — |
| 可选力场优化 | `mmff94`、`mmff94s`、`uff`，使用工具包默认迭代预算 | — |
| `native_control_source`（仅冻结对照） | `frozen_mmcif_chem_comp_atom_site` | `frozen_mmcif_atom_site` |
| RDKit 版本 | 已安装版本须等于 `tool_versions.rdkit.version` | 不一致时拒绝 |

**登记候选的准备。** 须有 `current` 状态的登记结构行（缺失或只有已替代行是输入错误）；以锁定的工具包重新推导 SMILES，核对行内的 `inchikey`、`net_charge`、`fragment_count` 与 `stereo_status`，不符则记 `preparation_failed` 并列出字段。随后依次做片段选择、立体策略、电荷规则、加显式氢、用协议 seed 做距离几何嵌入、可选的力场优化、立体检查并写 SD 文件。立体检查只把来源中已指定的立体元素与三维构象感知到的构型比较，任何差异记 `stereo_mismatch`；来源未指定的立体元素由嵌入按 seed 给出构型，记录报告三维感知的 `prepared_stereo_status`（通常为 `defined`）并注明受影响元素数；在 `block_if_unspecified` 下，状态为 `undefined` 或 `partially_defined` 的来源改为以 `stereo_unspecified` 阻止。M3.2.1 起，协议选择片段时立体策略作用于所选片段感知的立体状态而不是整结构；完整登记快照仍记录在 `source_structure`，并注明片段的立体状态。`rotatable_bond_count` 在状态图上、不含显式氢、按 RDKit 默认定义计算（带显式氢时默认计数会变，例如乙醇为 0 与 1）。

**冻结对照的准备。** 所提供冻结 mmCIF 字节的 SHA-256 须等于 `ligand_source.structure_file_sha256`；读取 `_chem_comp_atom`、`_chem_comp_bond` 以及 `control_comp_id` / `control_label_asym_id` 对应的 `_atom_site`。晶体坐标须是单模型、无替代位置、占据度为 1、原子名唯一，且组分每个重原子都有坐标。由有坐标的原子及其键构建参照分子，从晶体坐标感知立体，作为 `crystal_reference` 的 SD 文件返回。对接起始构象由组分图独立嵌入，晶体坐标从不带入嵌入；记录起始构象与晶体坐标在不叠加下的重原子 RMSD，须大于 0。晶体未建模的组分氢由工具包补入，其数须等于组分的氢原子数。

**原因码。**

| 条件 | 原因码 |
|---|---|
| 工具包无法读取 SMILES；组分无法构建或净化；组分含多个连通片段；任何晶体坐标问题；力场对分子无参数；对照氢原子数不符 | `unsupported_ligand` |
| 组分原子表缺失或不可读；键表缺失或不完整，包括芳香性标记 `pdbx_aromatic_flag` 缺列、`?`、`.` 或非 `Y`/`N`；某个原子没有任何键（协议的 `block_if_incomplete`） | `control_bonds_incomplete` |
| 登记行在锁定工具包下无法复现；起始构象与晶体坐标重合 | `preparation_failed` |
| 多片段来源未指定片段 | `fragment_not_selected` |
| 状态电荷与登记电荷或 `_chem_comp_atom` 电荷和按数值比较不等（任一侧为 `null` 时免比较），且 `charge_difference_policy = block` | `net_charge_mismatch` |
| `block_if_unspecified` 下来源立体未完全指定 | `stereo_unspecified` |
| 嵌入未产生构象；力场优化在工具包预算内未收敛 | `embedding_failed` |
| 已准备构象在已指定立体元素处与来源不同 | `stereo_mismatch` |
| 保留给后续文件检查，本版不产生 | `output_missing` |

`blocked` 记录不带输出文件。

**记录变化。** [`dock_ligand_preparation.schema.json`](../schemas/dock_ligand_preparation.schema.json) 仍为 `schema_version` 1.0（尚未发布）。新增 `outputs.crystal_reference`（已准备冻结对照的文件引用，登记候选为 `null`）和 `native_control` 对象（登记候选为 `null`）：`heavy_atom_count`、`hydrogen_atom_count`（从组分原子表读取的整数，原子表缺失或不可读时两者均为 `null`）、`component_net_charge`（M3.2.1 起必填：`_chem_comp_atom.charge` 之和，整数或 `null`；与两项计数同为整数或同为 `null`）、`reference_stereo_status`（从晶体参照感知，无法构建参照时为 `not_assessed`）、`start_conformer_rmsd_angstrom`（大于 0 的数或 `null`）。跨字段规则：登记候选的 `native_control` 与 `crystal_reference` 均为 `null`；冻结对照有 `native_control` 对象；已准备的冻结对照须有晶体参照文件、已评估的立体状态、整数计数、整数 `component_net_charge` 和 RMSD；已评估立体状态的冻结对照的三项组分事实同为整数；RMSD 要求存在嵌入 seed；`control_bonds_incomplete` 只用于冻结对照；`stereo_unspecified` 只与立体 `not_assessed` 同现。新增原因码 `control_bonds_incomplete`、`stereo_unspecified`。M3.2 审查时更正了一条 M3.1 规则：`net_charge_change_declared = true` 不再要求 `blocked` 记录必须给出整数 `net_charge`（无法读取的结构没有电荷）。

**验收（2026-12-26）。** 以下记录在 Windows 开发树（Python 3.12、RDKit 2026.09.1）完成；同一测试集在 WSL（Python 3.12.16、同一 RDKit 版本）930 项通过，10 项重放得到的标识、SDF 与晶体参照哈希及 RMSD 与 Windows 相同。`uv run ruff check .` 通过。对接与构象测试集（`tests/unit/test_dock*.py`、`tests/unit/test_docking*.py` 与 `tests/unit/test_chem_conformer.py`）930 项通过（819 + 111）；新增 `test_docking_ligand.py` 80 项、`test_chem_conformer.py` 111 项；变更 `test_dock_preparation_schemas.py` 297 → 344、`test_docking_links.py` 105 → 125、`test_dock_link_guards.py` 22 → 31。统一合成数据源 `dock_linked_fixture.py` 通过全部七份契约与 `check_links`，单字段变更表由 44 增至 54 项（43 项单独仍满足自身 Schema 但被关联检查拒绝，11 项被 Schema 本身拒绝）。主审另复现 10 项独立检查，包括：仅重原子的晶体坐标可准备（补入的氢数与组分表一致，立体由重原子感知）；组分原子表缺失或不可读时返回计数为 `null` 的 `blocked` 记录（审查发现并修复的缺陷）；部分指定立体在 `preserve_registered` 下准备并附注；M3.2 派生的标识与 SDF 哈希跨全部契约通过 `check_links`，篡改的映射哈希被拒绝；两个独立进程得到相同的状态 ID、构象 ID、SDF 与晶体参照哈希及相同的起始构象 RMSD。全量回归数字见[项目规划](project-plan.zh-CN.md#73-m3-受体与配体准备)。

**边界。** 已准备的记录只表示文件与事实在协议下生成，不表示配体结合或得到验证。确定性在同一 RDKit 版本下展示；本轮三个合成样例在 Windows 与 WSL 上的输出逐字节相同，但这只是这些样例上的观察，不构成跨平台逐字节一致的承诺。力场迭代预算是工具包默认值，不是协议参数；不收敛即阻止。`preserve_registered` 之外的质子化与互变异构规则未实现，Q2 不变；Q3（立体与盐）仅机械实现两种协议选项；Q4 参数来自协议；Q5（对照化学结构来源）只实现 `frozen_mmcif_chem_comp_atom_site` 一种选项。M3.2 实施时 Q1–Q11 均未决定。Q11 后续决议见 3.6。

**M3.2.1 一致性加固与收尾验收（2026-12-26）。** 独立一致性审查确认 M3.2 主功能已实现、回归测试通过，但指出六处一致性缺口，M3.2 的一致性验收当时未达成；此外，嵌入前被阻止的记录曾带构象标识而 seed 与参数为空，标识无法从记录重新推导。初次修复范围和本轮收尾契约如下。实现记录不代替独立验收；本节不预填测试数量、复验结果或关闭结论，由主审补充验收。

| 编号 | 问题 | 修复 |
|---|---|---|
| F01 | 两阶段 API 可绕过协议规则，状态可在另一协议下准备 | `LigandState` 携带 `resolved_protocol_id`；`prepare_conformer` 校验协议，以 `InputError` 拒绝在任何其他协议下解析的状态（指出两个协议 ID 并要求重新解析），并重跑支持策略与 RDKit 版本检查；缺少解析快照或仅替换协议标识的状态会被拒绝；协议内容相同、仅键序不同则接受；`prepare_ligand` 不变 |
| F02 | 状态的分子可在标识不变的情况下被替换 | 状态描述由解析与准备共用的同一函数构建；嵌入或记录前，`prepare_conformer` 从实际分子重算标准异构 SMILES 与净电荷，按状态内嵌记录与协议的质子化/互变异构规则重建描述符并重新推导 `ligand_state_id`，不一致即以 `InputError` 拒绝（“与其身份不符”）；冻结对照在解析时对晶体参照记 `reference_sha256`（标准 SMILES、形式电荷与按原子序的全部坐标的 SHA-256）并在准备时重算，参照被移动或改动、或状态丢失参照均拒绝；这些检查防意外就地修改，不防对抗性代码 |
| F03 | 冻结对照身份与未知电荷、键信息 | mmCIF 数据块名须与声明的 `pdb_id` 一致（不区分大小写），否则 `InputError` 并指出两者；`_chem_comp_atom.charge` 只接受带符号整数，`?`、`.`、缺 `charge` 列或其他文本使该行不可读，按 `control_bonds_incomplete` 阻止且组分事实为 `null`，注明行与字段；`_chem_comp_bond.pdbx_aromatic_flag` 缺列、`?`、`.` 或非 `Y`/`N` 同样使键表不完整并记 `control_bonds_incomplete` |
| F04 | 构象标识无法从记录重新推导，seed 数值写法未被统一约束 | 库产出的每条记录（含嵌入前被阻止的记录）都带计划中的 `embedding_seed` 与协议 `embedding_parameters`；协议 `preparation.ligand.embedding_seeds` 与非空记录 `embedding_seed` 统一只接受整数写法，浮点写法（含 `101.0`）和科学计数法（含等值的 `1.01e2`）均拒绝；`check_links` 对非空 seed 重新推导 `conformer_id`，不符即拒绝（缺参数在 `embedding_parameters` 拒绝）；统一合成夹具改用派生构象标识（状态 ID 仍为合成常量 `LSTATE-0123456789ab`；默认合成协议下候选 seed 101 为 `CONF-e947d11afa21`，对照 seed 202 为 `CONF-4c85aba3ddc3`） |
| F05 | 净电荷阻断策略未跨记录复核 | `check_links` 对 `net_charge` 与参照电荷按数值比较，仅任一侧为 `null` 时免比较；登记候选参照 `source_structure.net_charge`，冻结对照参照新增的 `native_control.component_net_charge`。未声明的数值差异只在带 `net_charge_mismatch` 的 `blocked` 记录上接受，否则在 `net_charge` 拒绝 |
| F06 | 选片段后立体策略仍按整结构判断 | 协议选择片段时，立体策略按所选片段感知的立体状态执行；完整登记快照仍保留在 `source_structure`，并注明片段的立体状态 |
| F07（收尾） | 解析后的状态对象可被意外就地修改，内部关联未覆盖全部派生事实 | 状态内部完整性校验同时绑定 `resolved_protocol_id`、阻断原因及 `native_control` 嵌套元数据，并在准备前核对；不一致即拒绝。该检查用于发现意外修改，不防对抗性代码 |

**M3.2.1 的 Schema 与 API 变化。** [`dock_ligand_preparation.schema.json`](../schemas/dock_ligand_preparation.schema.json) 仍为 `schema_version` 1.0（尚未发布）：新增必填 `native_control.component_net_charge`（整数或 `null`：`_chem_comp_atom.charge` 之和；恰在其余组分事实为 `null` 时为 `null`），已评估立体状态或已准备的冻结对照要求其为整数，三项组分事实同为 `null` 或同为整数；`embedding_seeds` 与非空 `embedding_seed` 统一拒绝浮点及科学计数法写法，`embedding_parameters` 与 `stereo_preservation` 的描述按上述语义更新；`check_links` 对非 `null` 电荷按数值比较，不对非空数值因解析类型而跳过比较。`LigandState` 携带 `resolved_protocol_id: str` 与 `reference_sha256: str | None`，其内部完整性校验还绑定阻断原因和 `native_control` 嵌套元数据；`prepare_conformer` 按校验协议 → 协议绑定 → 策略与工具包版本复核 → 参照身份 → 状态身份 → 内部快照核对 → 参数校验 → 嵌入的顺序执行；没有分子且无阻断原因的状态抛出 `InputError`。

**原验收记录（历史保留；已更正，不作为当前验收结论）。** 以下记录在 Windows 开发树（Python 3.12、RDKit 2026.09.1）完成。`uv run ruff check .` 通过。对接与构象测试集（`tests/unit/test_dock*.py`、`tests/unit/test_docking*.py` 与 `tests/unit/test_chem_conformer.py`）996 项通过（M3.2 时为 930 项）：`test_docking_ligand.py` 80 → 110、`test_dock_preparation_schemas.py` 344 → 357、`test_docking_links.py` 125 → 143、`test_dock_link_guards.py` 31 → 36。统一合成夹具仍通过全部七份契约与 `check_links`，单字段变更表由 54 项增至 58 项（46 项单独仍满足自身 Schema 但被关联检查拒绝，12 项被 Schema 本身拒绝）。主审复现 29 项独立检查，每个发现与每条新规则至少一项：各绕过路径均抛出 `InputError` 或返回 `blocked` 记录；夹具构象标识确为 `conformer_id` 派生值；过期的构象标识与未声明的电荷差异被 `check_links` 拒绝；选片段立体用例按修复后的行为执行。有效输入的行为不变：三个合成样例的状态标识、构象标识、SDF 与晶体参照哈希及起始构象 RMSD 与 M3.2 记录完全相同。全量回归数字见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。

**收尾验收（2026-12-26）。** 合成回归与独立反例复核通过，详见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。本轮合成乳酸对照在 Windows 与 WSL 上的起始构象坐标有差异。构象 ID 绑定生成参数，文件内容另以 SHA-256 核对。

**M3.2.1 边界。** `check_links` 仍不能重新推导 `ligand_state_id`（那需要 RDKit 与来源数据），准备目录的写出者在生成记录时负责核验该标识；seed 为空的记录无法核验构象标识。状态、参照与内部元数据复核防意外就地修改，不防对抗性代码。本轮仅用合成样例，不新增依赖，不填写或预设 G11，当时尚待确认的 Q11 已在 M3.3.1 前确认。

### 3.6 M3.3.1 依赖、协议与原子映射契约

Q11-A–E 已确认。正式目标为 Linux/WSL2 x86_64 CPython 3.12。使用
`uv sync --locked --extra dev --extra dock` 安装测试环境，单独安装 `dock` 也包含 RDKit。
Python 低于 3.12 时标记会跳过这些依赖，安装命令成功不能作为兼容性证据。
[软件许可](software-licenses.md)与数据许可分开记录。Q1–Q10 及其余 G11 事项仍待研究者确认。

- **协议。** `tool_versions.meeko` 限定为 Python 包 0.9.0。必须显式提供
  `preparation.meeko` 的 17 个字段，包括电荷模型、合并氢类型、水合、酰胺、刚性键及宏环设置。
  刚性键 SMARTS 与局部索引对逐项对应，索引从 0 开始且同一对不能重复，环尺寸下界不得大于上界。
  写出约束固定为 `add_index_map=true`、`remove_smiles=false`、`bad_charge_ok=false`。
  旧开发协议缺字段时拒绝，补齐后重新派生 `protocol_id`，不得套用合成夹具的科学取值。
- **原子来源。** 区分来源重原子、来源氢、新增氢与等价氢。已知来源标识须唯一。
  无法唯一归属的等价氢保留候选标识集合与母重原子，不强行指定单个来源。
  RNP 的来源、SDF 和 PDBQT 索引从 0 开始，Meeko REMARK 中的序号从 1 开始。
  已准备记录要求 SMILES、SMILES IDX 与 INDEX MAP。保留氢时还需 H PARENT
  （M3.3.2.1 起，保留氢指任何以 `H` 开头的 AD4 类型，不限于极性氢，见 3.8；
  M3.3.3 起改为五类角色，见 3.9）。
  已合并的非极性氢只关联母重原子，不占 PDBQT 序号。
- **重建证据。** 已准备记录要求重原子图、键级、芳香性、形式电荷、部分电荷有效性、
  立体化学和原子计数七项均通过。`check_links` 核对共晶对照重原子数和等价氢归属，
  声明的坐标容差须与 `tolerances.prepared_coordinate_angstrom` 一致，已准备记录的最大偏差
  不得超过该值。阻断记录须给出原因，可保留部分证据。
- **验收边界。** 本阶段检查声明的一致性。仅可选依赖测试在内存中调用上游 API 写出并重建合成分子。
  实际文件解析、双向映射与逐项互证仍属后续切片。未引入 Vina 或对接命令。

### 3.7 M3.3.2 配体 PDBQT 生成适配（库）

截至 2026-12-27，M3.3.2 已在开发树实现并通过验收（验收记录见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)），未发布。本切片只有库：`rnp.docking.pdbqt`，在配体适配器内延迟导入 Meeko（受体适配器见 §3.17）。导入 `rnp.docking` 本身不导入 Meeko（有测试）；Meeko 缺失时抛出 `DockUnavailable`（`InputError` 子类），提示 `uv sync --extra dock`。适配器把一个已准备配体构象（`rnp.docking.ligand` 的 `LigandPreparation.molecule`）转换成内存中的精确 PDBQT 字节：没有 receptor、搜索盒、任务或命令，不引入 Vina，不写磁盘。`rnp.structures.chem`（仍是唯一导入 RDKit 的模块）为适配器新增两个小原语：`smarts_atom_count` 与 `quiet_toolkit()` 日志上下文。双索引与原子映射（M3.3.3–M3.3.5）、配体准备记录整合（M3.3.6）、磁盘写出（M3.6）与真实体系不在本切片；Windows 仅作探索（Q11-B），正式目标仍是 Linux/WSL2 x86_64 CPython 3.12。M3.3.2.1 加固见 3.8；本节的氢分类、REMARK 规则与哈希以 3.8 为准。

**API。** `write_ligand_pdbqt(protocol, preparation, *, repeat=1) -> LigandPdbqt`，与 `DockUnavailable` 一并由 `rnp.docking` 导出。`LigandPdbqt` 的字段：

- `status`（`written` 或 `blocked`）、`pdbqt`（字节或 `None`）与 `sha256`；
- `remarks`：解析出的 `smiles` 值与 `smiles_idx`、`index_map`、`h_parent` 序号对，以及原子映射记录使用的四个 `*_present` 标志（阻断结果只带阻断前已取得的事实）；
- `atom_counts`：`sdf_atoms`、`sdf_heavy_atoms`、`pdbqt_atoms`、`pdbqt_heavy_atoms`、`pdbqt_polar_hydrogens`、`merged_hydrogens`；
- `torsdof`、`atom_types`、`meeko_settings`（协议的 17 个取值）、`meeko_version`、`reason_codes` 与 `notes`。

模块常量：`WRITER_CONSTANTS`、`PREPARATION_FIELDS`（14 个 preparation 设置名）、
`REQUIRED_REMARKS = ("SMILES", "SMILES IDX", "INDEX MAP")`、`PSEUDO_ATOM_TYPE_PREFIXES = ("G", "CG")`、
`PSEUDO_ATOM_TYPES = ("W",)` 与 `PDBQT_COORDINATE_ABS_LIMIT = 999.9995`。

**协议驱动的调用。** 协议 `preparation.meeko` 的 14 个 preparation 设置原样传给 `meeko.MoleculePreparation`；
三个固定的写出常量（`add_index_map=true`、`remove_smiles=false`、`bad_charge_ok=false`）传给
`PDBQTWriterLegacy.write_string`。协议未列出的 Meeko 选项沿用 Meeko 0.9.0 默认值，并受锁定的
`tool_versions.meeko` 约束。已安装的 Meeko 与 RDKit 版本都必须等于 `tool_versions`。

**检查顺序。** 依次执行，任一步不满足即中止：

1. 校验协议；准备记录须携带同一 `protocol_id`，状态为 `prepared`、带 `ligand_sdf` 输出且含分子；
2. 分子绑定：分子仍须逐字节复现记录的 SD 文件（SHA-256），准备后被改动过的分子拒绝；
3. Meeko 可导入，且 Meeko 与 RDKit 版本都等于协议 `tool_versions`；
4. 刚性 SMARTS 可解析，且每个索引对都落在其匹配范围内；
5. 分子前置条件：恰好一个构象、无隐式氢、单一片段、全部坐标有限且在 ±999.9995 Å 内
   （超出后 PDBQT 的 8 字符坐标列放不下符号与数值）；
6. 在分子副本上运行 Meeko 并捕获其输出；
7. 恰好一个分子设置；
8. 无伪原子；
9. 写入器报告成功；
10. 文本结构校验：记录类型在允许范围内，ATOM 行恰 79 列且各列位置符合文档，serial 等于行位，
    坐标/占据度/温度因子/电荷有限且与其列文本一致，结尾为 `TORSDOF <整数>`；
11. REMARK 检查；
12. `repeat=2` 时重新生成并逐字节比较，不可复现即拒绝；
13. 返回已写出的结果。

**原因码**（`dock_atom_mapping` 记录的词表）：

| 条件 | 原因码 |
|---|---|
| Meeko 抛出异常；未返回分子设置；报告失败（如无法为某个原子定类型）；写出文本未通过结构校验 | `preparation_failed` |
| 返回多于一个分子设置 | `multiple_molecule_setups`（从不静默挑选其中一个） |
| 出现大环胶水伪原子（类型 `G*`/`CG*`）或水（`W`） | `unsupported_pseudoatom` |
| 必需 REMARK 缺失、为空或与 ATOM 记录不一致 | `missing_pdbqt_remark` |

环境与输入问题一律抛 `InputError`，不转为 `blocked` 结果：另一协议下的准备记录、被阻止的准备、
准备后被改动的分子、Meeko 缺失（`DockUnavailable`）、Meeko 或 RDKit 版本与协议不符、
不可用的刚性设置、不满足前置条件的分子，以及 `repeat` 不可复现。
`repeat` 只接受 1 或 2，其他取值抛 `ValueError`（调用错误，与 `prepare_conformer` 一致）。

**REMARK 规则。** Meeko 把每条 REMARK 在 79 字符处折行，续行重复前缀。

- `REMARK SMILES` 恰好出现一次且值非空；
- `REMARK SMILES IDX` 携带整数对（SMILES 原子序号，PDBQT serial），其 serial 恰为 1..n 中
  去掉保留极性氢 serial 后的全部序号；
- `REMARK INDEX MAP` 携带整数对（输入分子原子序号，PDBQT serial），恰好覆盖 1..n 各一次，
  输入序号都在分子内；
- PDBQT 保留极性氢（类型 `HD`/`HS`）时，`REMARK H PARENT` 对每个极性氢恰有一对
  （母 SMILES 序号，氢 serial）；无保留极性氢时不要求任何对（Meeko 写出裸表头），
  `h_parent_present` 仅在至少有一对时为 True；无保留极性氢却出现对则拒绝。
  （此条的极性氢限定已由 3.8 的 M3.3.2.1 更正：保留氢指任何以 `H` 开头的 AD4 类型，
  不限于极性氢，现行规则见 3.8。）

REMARK 中的序号按 Meeko 的写法从 1 起；RNP 记录使用从 0 起的索引，换算已由 3.9 的 M3.3.3 建立。

**首版结构限制。** 伪原子与越界坐标被阻止或拒绝，不静默产出。这些是首版的结构限制，不是科学判断；
设置仍由协议决定。

**测试。** `tests/unit/test_docking_pdbqt.py` 57 项，全部要求 Meeko：Windows 上整文件以
"Meeko is not installed (optional extra 'dock')" 跳过，锁定 WSL 环境全部通过。
`tests/unit/test_chem_conformer.py` 增至 114 项（两个新原语在无 RDKit 与有 RDKit 下各覆盖）。
覆盖：`CCO`、`C[C@H](F)O`、`c1ccccc1O`、`C/C=C/C` 的正常路径（字节、SHA-256、计数、REMARK 事实，
以及标注为上游健全性检查的 Meeko 自带读取器重建）；确定性；冻结对照路径；协议绑定与分子完整性；
Meeko 与 RDKit 版本缺失或不符；刚性设置；分子前置条件；Meeko 异常；零个与两个分子设置；
大环胶水与水伪原子；每类 REMARK 缺陷；结构缺陷；`repeat`；不写任何文件；
以及导入 `rnp.docking` 不导入 Meeko。

**验证（2026-12-27，锁定 WSL：Python 3.12.16、Meeko 0.9.0、RDKit 2026.9.1）。**
主审独立重放 65 项检查，在两个独立进程中两次通过且 PDBQT 哈希相同：六个登记配体
（含 `INDEX MAP` 跨多行的长链与刚性大环）和冻结对照乳酸；适配器字节与相同设置下上游 Meeko
的原始输出逐字节一致；Meeko 自带读取器从字节重建相同规范 SMILES；计数与 ATOM 记录一致；
输入分子未被修改；上述各阻断与拒绝分支均直接或经替换写入器触发；含 `nan` 坐标、溢出列、
未知记录或缺结尾 `TORSDOF` 的被篡改文本均被阻止。Windows 上新测试文件跳过，导入隔离测试仍通过。
六个配体 PDBQT 的 SHA-256 前缀：乙醇 `4f6d7aad8c760387`、氟乙醇 `ab39759ae238864c`、
苯酚 `0760a212baffe0a6`、丁烯 `0f3906ddae745c6c`、长链 `e8e401727b5c02d7`、
刚性大环 `1f8e62adcd8371d5`；对照乳酸 `0a01d22d93478829`。（其中刚性大环与对照乳酸的哈希已因 3.8 的证据路径改变而更新为 `87c13a2198715583` 与 `6cc0e56828fb100f`。）

**边界。** 适配器只产出并检查字节：不从 PDBQT 重建分子，不构建原子映射（M3.3.3–M3.3.5），
也不接入配体或映射记录（M3.3.6）。写出 PDBQT 只表示字节在锁定协议下生成并通过结构与 REMARK
检查，不表示配体结合或得到验证。真实体系与 M3.7 仍等待研究者确认的完整 G11 协议。

### 3.8 M3.3.2.1 配体 PDBQT 生成一致性加固

截至 2026-12-27，M3.3.2 验收之后的独立审查确认五处一致性缺口，开发树按 M3.3.2.1 修复并补反例回归，未发布。加固不改变 M3.3.2 的范围：仍只有库（`rnp.docking.pdbqt` 与 `rnp.structures.chem` 的原语），不写磁盘，没有命令，不引入 Vina，Windows 仅作探索（Q11-B），正式目标仍是 Linux/WSL2 x86_64 CPython 3.12；未确认任何 G11 科学参数（Q1–Q10 仍开放），M3.3.3 尚未开始。写出 PDBQT 只表示字节在锁定协议下生成并通过下述检查，不表示配体结合或得到验证。

**收尾修订。** REMARK 关键字按完整关键字和分隔符匹配；仅当 Meeko 返回的 `setup.flexibility_model` 提供 `torsions_org` 时接受恰好一次 `REMARK Flexibility Score`，其格式和值与 `score` 一致且 `TORSDOF` 等于 `torsions_org`；`BRANCH` 的父 serial 仅允许属于当前直接所属刚性组。新增反例和七个合成样例的复验结果见[项目规划](project-plan.zh-CN.md#73-m3-受体与配体准备)。

| 编号 | 现象 | 修复 | 反例测试 |
|---|---|---|---|
| F01 | 保留的非极性氢被错误阻断。Meeko 0.9.0 对 PDBQT 中保留的每一个氢（无论 AD4 类型是非极性 `H` 还是极性 `HD`/`HS`）都写一对 `REMARK H PARENT`（母 SMILES 序号，氢 serial），而 `REMARK SMILES IDX` 只覆盖该 SMILES 的重原子 | 保留氢定义为任何类型以 `H` 开头的 PDBQT 原子；`LigandPdbqt.atom_counts` 新增 `pdbqt_nonpolar_hydrogens`，`h_parent` 对数等于 `pdbqt_polar_hydrogens` 加 `pdbqt_nonpolar_hydrogens`；四种 `merge_these_atom_types` 取值都能写出，乙醇分别为 `["H"]` → 4 个 PDBQT 原子（极性氢 1、非极性氢 0、合并 5）、`["H","HD"]` → 3（0、0、6）、`[]` → 9（1、5、0）、`["HD"]` → 8（0、5、1） | 丢弃保留氢的 H PARENT 对、非氢子项、多余对、母序号不在 SMILES IDX 第一列内等负例均按 `missing_pdbqt_remark` 阻断；四种合并设置的计数与 H PARENT 对数逐一断言 |
| F04 | `REMARK SMILES IDX` 第一列未核对，0 或重复序号曾被接受 | 见下方 REMARK 规则；SMILES 与原子对应关系的化学正确性已由 3.9 的 M3.3.3 与 3.10 的 M3.3.4 处理，与原 SDF 的逐项互证已由 3.11 的 M3.3.5 实现（未发布） | 首列为 0、重复序号等负例按 `missing_pdbqt_remark` 阻断 |
| F05 | 文本结构按前缀匹配：`ROOTJUNK`、被删除的 `ROOT`/`ENDROOT`、被改动的 `ENDBRANCH` 端点和空白原子类型都曾被记为 `written` | `_parse_structure` 按记录精确匹配并走一遍扭转树（见下方结构规则）；违反给出 `blocked` + `preparation_failed`，说明中注明行号 | 插入杂记录、删除行、改动端点、空白类型等负例均阻断且无原始异常逃逸 |
| F02 | 相同的 SDF 证据可能得到不同的 PDBQT 字节。SD 文件保留四位小数，适配器此前把全精度的内存分子交给 Meeko，坐标的舍入内编辑不改变记录的 SDF 字节却改变 PDBQT（三位小数） | `write_ligand_pdbqt` 要求 `preparation.files["ligand_sdf"]` 的字节 SHA-256 等于记录的 `outputs.ligand_sdf.sha256`，保留原有的分子逐字节复现检查，从记录字节用新原语 `chem.molecule_from_sdf` 读回分子（严格：恰好一条记录、氢保持显式），要求其重新序列化得到相同字节（否则 `InputError` 指名 `tool_versions.rdkit.version`，即环境不可复现），并把该分子交给 Meeko。PDBQT 因此只是记录 SD 字节与协议的函数 | 舍入内的坐标编辑不再改变字节（对四个分子枚举 80 处此类编辑逐一核对） |
| F03 | 准备记录绑定不完整：清空 `files`、把 `embedding_seed` 改成 999、连同记录 `protocol_id` 一起换协议的 `charge_model` 都曾照常写出；删除 `conformer_id` 曾以原始 `KeyError` 逃逸 | `LigandPreparation` 新增 `record_snapshot_sha256`（构建准备时对记录规范 JSON 算出的 SHA-256，既有构造无需改动）；入口按下方顺序检查，每个问题都是指名字段的 `InputError` | 就地篡改记录、改 seed、换协议、删除 `conformer_id` 等负例均被拒绝并指名字段 |

**REMARK 规则（M3.3.2.1 全量，取代 3.7 的极性氢限定）。** 违反任一条给出 `blocked` + `missing_pdbqt_remark`，说明中注明涉及哪条 REMARK；REMARK 中的整数至多 15 位，branch/TORSDOF 整数至多 9 位，超长数字成为注明原因的阻断结果而不是原始 `ValueError`。Meeko 把每条 REMARK 在 79 字符处折行，续行重复前缀。关键字按完整关键字及分隔符匹配，关键字后只能出现字段分隔符或到达行尾，不能把粘连了其他后缀的行当作目标 REMARK。

- `REMARK SMILES` 恰好出现一次，值非空且工具包可解析；
- `REMARK SMILES IDX` 携带整数对（SMILES 原子序号，PDBQT serial），第一列恰好是 1..N 各一次（N 为该 SMILES 按写法的原子数，显式氢计入），其 PDBQT serial 都在 1..n 内且不重复；
- `REMARK INDEX MAP` 规则不变：携带整数对（输入分子原子序号，PDBQT serial），PDBQT serial 恰为 1..n 各一次，输入序号唯一且都在分子内；
- `REMARK H PARENT`：子项连同 SMILES IDX 的 PDBQT serial 一起划分全部 PDBQT 原子（每个原子恰在其中之一）；每个子项都是氢类型原子；每个保留氢恰有一对；每个母序号都是某个 SMILES IDX 第一列的值；无保留氢时 Meeko 写出裸表头，`h_parent_present` 仅在至少有一对时为 True。

**扭转树结构规则（F05）。** 全部 REMARK 行在结构之前；结构以整行 `ROOT` 开始、至少一个 `ATOM`、以整行 `ENDROOT` 结束；`BRANCH`/`ENDBRANCH` 按 Meeko 的 `%3d %3d` 间距书写；`ATOM` 按既有 79 列格式核对，原子类型列左对齐且非空；`BRANCH a b` 的 `b` 必须是下一个 serial（等于已写原子数加 1）、`a` 必须是当前直接所属刚性组（最内层 `ROOT` 或未闭合 `BRANCH` 所辖原子集合）中已经写出的 serial，且其后紧跟 serial 为 `b` 的 `ATOM`；`ENDBRANCH` 必须等于最内层未闭合的 `BRANCH`；`ENDROOT` 之后的 `ATOM` 只能出现在未闭合的 branch 内；到 `TORSDOF` 时不得有未闭合 branch。仅当 Meeko 返回的 `setup.flexibility_model` 提供 `torsions_org` 时，才允许恰好一次 `REMARK Flexibility Score`，其格式和值必须与同一模型的 `score` 一致，且 `TORSDOF` 必须等于该 `torsions_org`；无此证据时，`TORSDOF` 必须等于 `BRANCH` 行数，且不接受 `REMARK Flexibility Score`。实测 `untyped_macrocycles=true` 时 `C1CCCCCCCCCCC1` 可合法走该路径且没有伪原子，是否接受仍以上述 `torsions_org` 证据为准。空行、`TORSDOF` 之后的文本与未知记录一律拒绝。畸形 Meeko 输出不再让原始异常逃逸。

**入口检查顺序（F03）。** `write_ligand_pdbqt` 依次执行，任一步不满足即以 `InputError` 拒绝并指出字段（如 `ligand_preparation.record`、`conformer_id`、`ligand_state_id`、`net_charge`、`ligand_preparation.files.ligand_sdf`、`outputs.ligand_sdf.sha256`）：记录须是 mapping；其规范 JSON 的 SHA-256 须等于 `record_snapshot_sha256`（就地篡改的记录拒绝）；新公开助手 `preparation_record_problems(protocol, record)` 须为空——它运行 M3.2 的中间 Schema 校验，从 `ligand_state_id`、`embedding_parameters` 与 `embedding_seed` 经新的公开 `conformer_identity_problems` 重推 `conformer_id`（文本不变，并与 `check_links` 共用），证据分子存在后再从记录与该分子重推 `ligand_state_id` 和 `net_charge`；然后是既有的协议 ID、状态与输出检查；最后是 F02 的证据检查。已记录的边界：在另一个协议下完全自洽、快照也匹配的手工记录无法与该协议下的真实准备区分——转换从不重跑嵌入，PDBQT 仍是记录 SD 字节与协议的函数；seed 是否被接纳仍由 link check 的协议-seed 规则决定。

**新工具原语。** `rnp.structures.chem`（仍是唯一导入 RDKit 的模块，延迟导入）新增 `molecule_from_sdf(data)` 与 `smiles_atom_count(smiles)`（SMILES 按写法的原子数，显式氢计入）。

**可重放验收夹具。** `tests/unit/dock_pdbqt_samples.py` 把 M3.3.2 验收的七个样例连同完整合成输入（SMILES、结构 ID、seed、配体与 Meeko 设置）和完整 SHA-256 字面量固化为数据，`render_table()` 给出确定性表格；`tests/unit/test_docking_pdbqt_samples.py`（10 项）以 `repeat=2` 重放全部七个样例并核对哈希、torsdof 与计数。Meeko 测试只在锁定 WSL 环境运行，Windows 按设计跳过。

| 样例 | 类型 | SMILES | seed | 配体设置 | Meeko 设置 | torsdof | PDBQT 原子数 | SHA-256 前 16 位 |
|---|---|---|---|---|---|---|---|---|
| 乙醇 | registered | `CCO` | 101 | — | — | 1 | 4 | `4f6d7aad8c760387` |
| 氟乙醇 | registered | `C[C@H](F)O` | 101 | — | — | 1 | 5 | `ab39759ae238864c` |
| 苯酚 | registered | `c1ccccc1O` | 101 | — | — | 1 | 8 | `0760a212baffe0a6` |
| 丁烯 | registered | `C/C=C/C` | 101 | — | — | 0 | 4 | `0f3906ddae745c6c` |
| 长链 | registered | `CCCCCCCCCCCC(=O)OCCCCCC` | 101 | `force_field_optimize=false` | — | 16 | 20 | `e8e401727b5c02d7` |
| 刚性大环 | registered | `C1CCCCCCCCCCC1` | 101 | `force_field_optimize=false` | `rigid_macrocycles=true` | 0 | 12 | `87c13a2198715583` |
| 对照乳酸 | frozen_control | —（冻结组分 `LIG`） | 202 | `force_field_optimize=false` | — | 2 | 7 | `6cc0e56828fb100f` |

**验证（2026-12-27，锁定 WSL：Python 3.12.16、Meeko 0.9.0、RDKit 2026.9.1）。** 主审独立重放 93 项检查，在两个独立进程中两次通过且七个样例的哈希相同；五个发现的全部复现用例关闭：四种合并设置的乙醇均写出，舍入内的坐标编辑不改变字节（对四个分子枚举 80 处此类编辑），篡改记录抛出指名字段的 `InputError`，SMILES IDX 与文本结构缺陷被阻止且无原始异常逃逸；适配器字节等于从记录 SDF 读回分子的原始 Meeko 输出；Meeko 自带读取器从字节重建相同规范 SMILES（仅作标注的健全性检查）。测试：`tests/unit/test_docking_pdbqt.py` 88 项（其中 31 项为 F01/F04/F05 的新反例）；新增 `tests/unit/test_docking_pdbqt_evidence.py` 20 项（F02/F03）；`tests/unit/test_docking_ligand.py` 新增快照与记录内容助手的 5 项（现 115 项）；两个新原语的用例在 `tests/unit/test_chem_conformer.py`。全量回归计数见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。

**边界。** 加固仍是字节级检查：加固自身不从 PDBQT 重建分子，也不接入配体或映射记录——“不构建原子映射”的限制已由 3.9 的 M3.3.3 解除，独立重建已由 3.10 的 M3.3.4 实现，与原 SDF 的逐项互证仍属 M3.3.5，记录整合属 M3.3.6；写出 PDBQT 不表示配体结合或得到验证；刚性大环与对照乳酸两个样例哈希的变化是预期的双重舍入（新旧值都能在两个独立进程中复现），不是非确定性。

### 3.9 M3.3.3 双索引与原子映射

截至 2026-12-27，M3.3.3 已在开发树实现并通过验收（验收记录见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)），未发布。本切片把 M3.3.2 写出的 PDBQT 字节与记录的 SDF 对应起来：`dock_atom_mapping` 契约在任何代码之前按五类原子角色修订，新库 `rnp.docking.mapping` 建立每 SDF 原子一行、带正向与反向索引的映射。仍是只有库：不写磁盘，没有命令，不引入 Vina，Windows 仅作探索（Q11-B），正式目标仍是 Linux/WSL2 x86_64 CPython 3.12；未选择任何 G11 科学取值（Q1–Q10 仍开放）。独立重建已由 3.10 的 M3.3.4 实现（未发布），七项互证已由 3.11 的 M3.3.5 实现（未发布），配体准备记录整合（M3.3.6）仍属规划。Schema 修订仍在 `schema_version` 1.0（尚未发布）内完成；首份草稿的三处缺陷（一个无法满足的角色、一处 `oneOf` 误放在 `properties` 内、一条不可达的原因码分支）在实现期被发现并在验收前修复，修订后的 Schema 通过 `check_schema`、角色/类型矩阵与阻断记录的理由码用例。

**五类角色。** [`schemas/dock_atom_mapping.schema.json`](../schemas/dock_atom_mapping.schema.json) 的每行恰有五类角色之一，取代此前的三类词表（`polar_hydrogen` 已从 Schema 移除）。

| 角色 | 含义 |
|---|---|
| `heavy` | 重原子：是 PDBQT 原子，有自己的 `pdbqt_atom_index` |
| `retained_polar_hydrogen` | 保留的极性氢：是 PDBQT 原子，AD4 类型以 `HD`/`HS` 开头 |
| `retained_nonpolar_hydrogen` | 保留的非极性氢：是 PDBQT 原子，AD4 类型以 `H` 开头但不以 `HD`/`HS` 开头 |
| `merged_polar_hydrogen` | 被合并进母重原子的极性氢：不是 PDBQT 原子，复用母原子的 `pdbqt_atom_index`；Meeko 0.9.0 在其 setup 中保留该氢自身的类型 |
| `merged_nonpolar_hydrogen` | 被合并进母重原子的非极性氢：同上 |

**来源原子与等价氢。** 来源原子由研究者于 2026-12-27 确认：登记配体的来源原子是登记状态 SMILES 按写法解析出的原子——重原子加上 SMILES 显式写出的氢，`source_atom_index` 为位置，`source_atom_id` 为 `idx:<index>`；冻结对照的来源原子是组分 `_chem_comp_atom` 表的各行，`source_atom_id` 为该行的 atom_id。等价氢只在来源氢之间判定：同一母重原子且在制备分子上具有相同对称秩（`chem.symmetry_ranks`）；k>1 的等价类使该类每行为 `equivalent_hydrogen`，整类列在 `equivalent_source_atom_ids`。新增必填行字段 `ad4_atom_type` 记 Meeko 指派的 AD4 类型。行规则：重原子的 `mapping_origin` 为 `source_heavy_atom`、无 owner、AD4 类型不以 `H` 开头；氢行的元素为 `H`、owner 为整数、AD4 类型以 `H` 开头；极性角色当且仅当类型匹配 `^H[DS]$`；`added_hydrogen` 的来源索引与标识均为 `null`；`source_hydrogen` 的来源索引与标识均存在且类为空；`equivalent_hydrogen` 的类非空且来源索引与标识同有或同无。

**计数、REMARK 事实与双索引。** `atom_counts` 新增三个必填字段 `pdbqt_polar_hydrogens`、`pdbqt_nonpolar_hydrogens` 与 `merged_hydrogens`，含义与 `rnp.docking.pdbqt.LigandPdbqt.atom_counts` 的同名段一致。`pdbqt_remarks` 保留四个 `*_present` 标志，新增四个必填事实 `smiles`、`smiles_idx`、`index_map` 与 `h_parent`，逐字记录 Meeko 写出的 1 基序号（阻断记录允许为 `null`）；`REMARK INDEX MAP` 的数对是（输入原子序号，PDBQT serial）。顶层新增必填 `sdf_to_pdbqt`（正向索引：每个 SDF 原子一项，`{sdf_atom_index, pdbqt_atom_index, role}`）与 `pdbqt_to_sdf`（反向索引：每个 PDBQT 原子一项，`{pdbqt_atom_index, sdf_atom_index, role, merged_hydrogen_sdf_indices}`，制备记录上为数组）；映射行每 SDF 原子一行，行 i 的 `sdf_atom_index` 为 i。理由码证词收紧：保留氢行要求 `h_parent_present: true`；`missing_pdbqt_remark` 要求至少缺一项 REMARK 事实。

**记录接缝。** Schema 要求 `prepared` 映射记录带七项通过的重建检查；独立重建已由 3.10 的 M3.3.4 实现，七项互证已由 3.11 的 M3.3.5 实现（其 `CrossCheck.reconstruction()` 给出 `record_with` 所需的九个键），`build_atom_mapping` 本身仍不重建、不互证，仍返回 `record` 为 `None` 的 `AtomMapping`；`AtomMapping.record_with(reconstruction)` 接受外部产出的重建证据，要求七项布尔全真、两个数值齐备，经 Schema 与计数检查通过后才返回 `prepared` 记录。构建器不伪造重建证据，也不产出 `blocked` 记录。

**实现。** 新库 `src/rnp/docking/mapping.py`（由 `rnp.docking` 导出）提供 `build_atom_mapping(protocol, preparation, pdbqt, *, source_atoms=None, directory="mappings", pdbqt_path=None) -> AtomMapping` 及 `ROLES`、`MAPPING_ORIGINS`、`SOURCE_HYDROGEN_ORIGINS`、`AtomMapping`。入口先绑定准备记录（记录快照摘要、协议标识、记录的 SD 字节哈希与分子往返），要求同一 Meeko 设置下 `written` 的 `LigandPdbqt`；再经新的 `rnp.docking.pdbqt.read_setup_facts(protocol, preparation) -> SetupFacts` 重新推导 Meeko setup 事实。配体适配器为每个输入原子给出 `index`、`is_hydrogen`、`ad4_atom_type`、`is_merged`、`parent_index`、`atomic_num`，另有 `smiles_order`——并在建立任何对应之前按原子逐项核对 REMARK 事实与 setup 事实（INDEX MAP 的覆盖与合并原子在其中的缺席、每个重原子的 SMILES IDX serial、保留氢的子 serial 与母 SMILES 序号、原子类型）；然后建立每 SDF 原子一行、计数与正反索引。`rnp.structures.chem`（仍是唯一导入 RDKit 的模块）为此新增 `symmetry_ranks` 与 `canonical_ranks` 两个原语。

**M3.3.3.1 来源身份。** 登记结构按完整 SMILES 原始位置编号。沿用已选片段，例如 `O.CCO` 选 1 时乙醇重原子仍为 1、2、3。制备保留片段内重原子次序，按该顺序追溯对称重原子。规范 SMILES 用于比对分子，规范秩不能证明对称原子的来源身份。

单独写出的 `[H]` 有自己的来源位置。按母重原子将其依序分配到 SDF 氢行，余下的氢为新增氢。等价来源氢保留整组标识。此约定只用于确定性记账，无法证明物理上等价氢的个体身份。冻结对照在解析时保存组件表的有序标识和元素，外部 `source_atoms` 须逐行匹配。仍要求对照表与 SDF 一一对应。

**M3.3.3.1 证据绑定。** `LigandPdbqt` 携带协议、配体状态、构象标识和输入 SDF 的 SHA-256。旧开发对象缺少绑定时须重新生成。构建器核对实际字节和摘要、版本及设置，按记录的 SDF 重放写出，逐字段比对结果。SDF 与 PDBQT 不能共用路径。畸形 REMARK 数对按字段报告 `InputError`。重放依赖原 SDF，不能代替 M3.3.4 的独立重建；独立重建现已实现（见 3.10），七项互证也已实现（见 3.11）；记录整合其后已由 3.12 的 M3.3.6 实现；`build_atom_mapping` 本身仍返回 `AtomMapping.record` 为 `None`（不伪造互证证据），完整映射记录由 M3.3.6 整合库产出。

INDEX MAP 必须对应全部未合并行，SMILES IDX 覆盖重原子，H PARENT 的母子序号经 SMILES IDX 和实际 owner 互核。`record_with` 要求偏差和容差均有限，声明容差等于协议值，偏差在零与该上限之间（含两端）。

**跨表检查。** `src/rnp/docking/_atom_counts.py` 的 `atom_count_problems` 从行派生全部计数并核对：行位、角色与 AD4 极性一致、来源索引与标识唯一、owner 引用、合并行复用母原子的 PDBQT 索引、重原子与保留行上 PDBQT 索引的唯一性与范围、三条 REMARK 事实的长度（`smiles_idx` 对重原子行、`h_parent` 对保留行、`index_map` 对 PDBQT 原子）及 INDEX MAP 的 PDBQT serial（第二列）恰为 1..pdbqt_atoms 各一次、正向索引等于行、反向索引覆盖每个 PDBQT 原子且其角色、SDF 原子与递增的合并列表正确。`links.py` 新增：登记配体的重原子行必须用 `idx:<source_atom_index>`；冻结对照的 `source_heavy_atoms` 必须等于 `native_control.heavy_atom_count`，来源氢行不得超过 `native_control.hydrogen_atom_count`。配体准备记录尚不携带 PDBQT 侧计数（M3.3.6），因此不存在更进一步的跨记录计数比较。一条消息文本随本次修订由“合并非极性氢必须等于其母原子的 PDBQT 索引”改为“合并氢必须等于其母原子的 PDBQT 索引”。

**联合验收。** `tests/unit/dock_mapping_acceptance.py` 把七个合成样例 × 四种 `merge_these_atom_types` 设置 = 28 格的观测字面量（PDBQT 哈希、八项计数、每个 SDF 原子的角色与 PDBQT 索引、每个 PDBQT 原子的反向条目、来源标识、AD4 类型）固化为数据，在两个 WSL 进程中各观测一次；`tests/unit/test_docking_mapping_acceptance.py`（31 项）逐格重放。RP/RN/MP/MN 分别是保留极性氢、保留非极性氢、合并极性氢、合并非极性氢的计数；merge 列的 `none` 表示合并设置为 `[]`。

| 样例 | merge | SDF 原子 | PDBQT 原子 | heavy | RP | RN | MP | MN | 来源氢 | 等价氢 | 新增氢 | SHA-256 前 16 位 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 乙醇 | `["H"]` | 9 | 4 | 3 | 1 | 0 | 0 | 5 | 0 | 0 | 6 | `4f6d7aad8c760387` |
| 乙醇 | `["H","HD"]` | 9 | 3 | 3 | 0 | 0 | 1 | 5 | 0 | 0 | 6 | `649108e82e4adc0e` |
| 乙醇 | `none` | 9 | 9 | 3 | 1 | 5 | 0 | 0 | 0 | 0 | 6 | `9db85d607315e47d` |
| 乙醇 | `["HD"]` | 9 | 8 | 3 | 0 | 5 | 1 | 0 | 0 | 0 | 6 | `69963321a711d861` |
| 氟乙醇 | `["H"]` | 9 | 5 | 4 | 1 | 0 | 0 | 4 | 0 | 0 | 5 | `ab39759ae238864c` |
| 氟乙醇 | `["H","HD"]` | 9 | 4 | 4 | 0 | 0 | 1 | 4 | 0 | 0 | 5 | `a001e0ae7f7901cb` |
| 氟乙醇 | `none` | 9 | 9 | 4 | 1 | 4 | 0 | 0 | 0 | 0 | 5 | `dac5ae083c943756` |
| 氟乙醇 | `["HD"]` | 9 | 8 | 4 | 0 | 4 | 1 | 0 | 0 | 0 | 5 | `6c1cbe1a3cbe410e` |
| 苯酚 | `["H"]` | 13 | 8 | 7 | 1 | 0 | 0 | 5 | 0 | 0 | 6 | `0760a212baffe0a6` |
| 苯酚 | `["H","HD"]` | 13 | 7 | 7 | 0 | 0 | 1 | 5 | 0 | 0 | 6 | `24863e50773a0148` |
| 苯酚 | `none` | 13 | 13 | 7 | 1 | 5 | 0 | 0 | 0 | 0 | 6 | `daa1c1f5352062ed` |
| 苯酚 | `["HD"]` | 13 | 12 | 7 | 0 | 5 | 1 | 0 | 0 | 0 | 6 | `bb48fc1ff85e7cc6` |
| 丁烯 | `["H"]` | 12 | 4 | 4 | 0 | 0 | 0 | 8 | 0 | 0 | 8 | `0f3906ddae745c6c` |
| 丁烯 | `["H","HD"]` | 12 | 4 | 4 | 0 | 0 | 0 | 8 | 0 | 0 | 8 | `0f3906ddae745c6c` |
| 丁烯 | `none` | 12 | 12 | 4 | 0 | 8 | 0 | 0 | 0 | 0 | 8 | `d0769ce97490842c` |
| 丁烯 | `["HD"]` | 12 | 12 | 4 | 0 | 8 | 0 | 0 | 0 | 0 | 8 | `d0769ce97490842c` |
| 长链 | `["H"]` | 56 | 20 | 20 | 0 | 0 | 0 | 36 | 0 | 0 | 36 | `e8e401727b5c02d7` |
| 长链 | `["H","HD"]` | 56 | 20 | 20 | 0 | 0 | 0 | 36 | 0 | 0 | 36 | `e8e401727b5c02d7` |
| 长链 | `none` | 56 | 56 | 20 | 0 | 36 | 0 | 0 | 0 | 0 | 36 | `57043777a4c63833` |
| 长链 | `["HD"]` | 56 | 56 | 20 | 0 | 36 | 0 | 0 | 0 | 0 | 36 | `57043777a4c63833` |
| 刚性大环 | `["H"]` | 36 | 12 | 12 | 0 | 0 | 0 | 24 | 0 | 0 | 24 | `87c13a2198715583` |
| 刚性大环 | `["H","HD"]` | 36 | 12 | 12 | 0 | 0 | 0 | 24 | 0 | 0 | 24 | `87c13a2198715583` |
| 刚性大环 | `none` | 36 | 36 | 12 | 0 | 24 | 0 | 0 | 0 | 0 | 24 | `48878ff64ebd0b53` |
| 刚性大环 | `["HD"]` | 36 | 36 | 12 | 0 | 24 | 0 | 0 | 0 | 0 | 24 | `48878ff64ebd0b53` |
| 对照乳酸 | `["H"]` | 11 | 7 | 6 | 1 | 0 | 0 | 4 | 2 | 3 | 0 | `6cc0e56828fb100f` |
| 对照乳酸 | `["H","HD"]` | 11 | 6 | 6 | 0 | 0 | 1 | 4 | 2 | 3 | 0 | `d2427581d7a95150` |
| 对照乳酸 | `none` | 11 | 11 | 6 | 1 | 4 | 0 | 0 | 2 | 3 | 0 | `671a79e45cb933a3` |
| 对照乳酸 | `["HD"]` | 11 | 10 | 6 | 0 | 4 | 1 | 0 | 2 | 3 | 0 | `d2861c0078e798a6` |

表中的关键观察：不含极性氢的样例（丁烯、长链、刚性大环）在 `["H"]` 与 `["H","HD"]` 下、以及在 `[]` 与 `["HD"]` 下给出逐字节相同的 PDBQT，表中每两行哈希相同；七个 `merge=["H"]` 格复现 M3.3.2.1 的样例哈希；登记样例只有 `added_hydrogen` 行；对照乳酸有一个等价氢类（甲基三重氢）与两行普通 `source_hydrogen`；重原子的 `pdbqt_atom_index` 随合并设置变化，因为 Meeko 沿其扭转树为 PDBQT 原子编号，而重原子行的其余字段保持不变。

**验证（2026-12-27，锁定 WSL：Python 3.12.16、Meeko 0.9.0、RDKit 2026.9.1）。** 主审独立重放 206 项检查，在两个独立进程中两次通过且 28 格摘要相同。参照映射不经被测库计算——直接取 Meeko setup 的 `is_ignore`/`atom_type`/`graph` 与 REMARK 行——并逐行比较：28 格中角色、PDBQT 索引、owner 与 AD4 类型全部一致；计数与参照及 `LigandPdbqt.atom_counts` 一致；正向索引等于行，反向索引是其逆；每条拒绝路径抛出 `InputError`；两次构建相等；夹具的 28 格字面量与独立摘要逐格相等。测试：`tests/unit/test_dock_preparation_schemas.py` 的夹具按五类角色重建并为每条新规则配反例；`tests/unit/dock_linked_fixture.py` 新增两个变异；`tests/unit/test_dock_atom_counts.py` 42 项；`tests/unit/test_dock_link_guards.py` 新增 3 项；新增 `tests/unit/test_docking_mapping.py` 25 项（7×4 网格、对照标识、等价类、来自记录字节的 setup 事实、拒绝路径、确定性、不写文件）；新增 `tests/unit/dock_mapping_acceptance.py` 与 `tests/unit/test_docking_mapping_acceptance.py` 31 项。Meeko 测试只在锁定 WSL 环境运行，Windows 按设计跳过；全量回归计数见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。

**边界。** 本切片不实现独立重建、七项互证与配体准备记录整合（独立重建已由 3.10 的 M3.3.4 补上，七项互证已由 3.11 的 M3.3.5 补上，记录整合已由 3.12 的 M3.3.6 实现；本切片的 `AtomMapping.record` 本身仍为 `None`）。已建立的映射只表示在记录的 SDF 字节、锁定协议与写出的 PDBQT 之间经逐项核对派生的对应关系，不是结合证据，也不表示配体结合或得到验证。不引入 Vina，不写磁盘，没有命令；真实体系仍等待研究者确认的完整 G11 协议。

### 3.10 M3.3.4 独立重建（库）

截至 2026-12-28，M3.3.4 已在开发树实现并通过验收（验收记录见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)），未发布。本切片只有库：不写磁盘，没有命令，不引入 Vina，Windows 仅作探索（Q11-B），正式目标仍是 Linux/WSL2 x86_64 CPython 3.12；未选择任何 G11 科学取值（Q1–Q10 仍开放）。新库 `rnp.docking.rebuild` 仅凭写出的 PDBQT 字节及其 REMARK 独立重建配体分子，为后续七项互证（M3.3.5）与配体准备记录整合（M3.3.6）提供独立证据；验收前的主审评审发现首份实现的八处缺陷并已在本切片内修复（见"主审修订"，不另设加固切片）。

**输入与独立性。** `rebuild_ligand_from_pdbqt(pdbqt)` 只接受 `bytes`（其余抛 `InputError`），从精确的 PDBQT 字节重建一个配体分子：结构记录（带 serial、坐标与部分电荷的 ATOM 行，ROOT/BRANCH/ENDBRANCH 扭转树，TORSDOF）加 Meeko 风格的 `REMARK SMILES`、`REMARK SMILES IDX`、`REMARK H PARENT`（`REMARK INDEX MAP` 指向输入分子，只记其是否存在）。它有自己的读取器，刻意独立于 `rnp.docking.pdbqt` 的写出侧解析器（有测试钉住两者对合法文本一致、对同样的畸形 ATOM 行拒绝）；从不读取制备 SDF、Meeko setup 事实或原子映射——原始 SDF 留给 M3.3.5 的比较，测试中只作为测试对照（oracle）出现。RDKit 仅经 `rnp.structures.chem` 调用；从不导入 Meeko；不写任何文件。

**三种结果。** [`schemas/dock_pdbqt_rebuild.schema.json`](../schemas/dock_pdbqt_rebuild.schema.json) 在任何代码之前写就（`schema_version` 1.0，未发布），把三种结果分开记录：

| 状态 | 含义 | `reason_codes` | `molecule` |
|---|---|---|---|
| `rebuilt` | 构建出分子且全部内部检查通过 | 空 | 存在：恰好一条 3D 构象，立体由坐标感知 |
| `failed` | 字节被读取但自相矛盾或无法解析 | `pdbqt_reconstruction_mismatch`、`stereo_conflict`、`unsupported_pseudoatom` 之一或多个 | `null` |
| `insufficient_information` | 结构记录完好但缺重建图所需的 REMARK 记录 | 恰为 `["missing_pdbqt_remark"]` | `null` |

未执行的重建产不出报告：没跑过的重建与失败的重建都不会被记为 `rebuilt`。理由码是原子映射记录词表限于这四码的子集（跨 Schema 测试钉住子集关系）。

**报告契约。** 报告必含 `pdbqt_sha256`（输入字节的精确哈希）、`toolkit_version`、`structure`（原子带 AD4 类型、坐标与部分电荷；扭转树带 root、按 BRANCH 行序排列的 branches 与 torsdof；结构读不出来时为 `null`）、`remarks`（四条 REMARK 各自是否被找到——注意此处 `h_parent_present` 指 `REMARK H PARENT` 记录被找到，有无数对皆可，与原子映射记录中"至少存在一对"的含义不同——以及 REMARK SMILES 文本与原子数、数对数目）、`molecule`（PDBQT 序的原子带元素、AD4 类型、形式电荷、芳香标志、保留与合并氢计数；按 (atom_1, atom_2) 排序的完整键表，键型为 single/double/triple/aromatic；重建分子的规范异构 SMILES；净形式电荷；部分电荷和；立体元素带 REMARK SMILES 声明的标签与坐标感知的标签）与 `notes`（点名行或原子的确定性诊断）。`rebuild_record_problems(record, location)` 返回报告超出 Schema 的问题（严格 JSON、结构索引、扭转树、REMARK 计数、分子与结构一致、元素与氢记账、键、电荷和、立体元素）；空列表表示报告内部一致。确认来源还需对原始字节复算哈希并重新执行重建。报告通不过自身检查属库缺陷，抛 `RuntimeError`；缺 RDKit 抛 `ChemUnavailable`。

**M3.3.4.1 报告复核。** 未发布的 Schema 1.0 在扭转树中增加必填的 `flexibility_score`，缺少对应 REMARK 时为 `null`。成功报告的 `molecule.smiles_idx` 与 `molecule.h_parent` 保留原始顺序的一基整数对，分别表示 SMILES 原子与 PDBQT 序号、SMILES 母原子与 PDBQT 氢序号。没有额外氢时后者为 `[]`。结构、键和立体元素表仍用零基索引。旧开发报告需从原始字节重建。

复核器先检查整数类型、原子覆盖、父组顺序与分支端点，再用报告中的 REMARK、ATOM 和扭转树重放构图及坐标立体感知，逐项核对计数、原子、键、规范异构 SMILES 和立体元素。成功报告的语义复核需要 RDKit，无需 Meeko、SDF 或上游映射。仅凭报告无法排除输入和派生字段被一起替换。

**读取顺序与内部检查。** 分五个阶段，首个失败决定状态：

- **S 结构记录。** 仅可打印 ASCII 与 LF，ATOM 恰 79 列且固定空白列不得占用。TORSDOF 位于末行，须等于 BRANCH 数。仅当存在唯一、有限且符合 `REMARK Flexibility Score: %8.3f` 的记录时允许不同，并记录无法从字节验证原始扭转数的说明。
- **T 原子类型。** Meeko 胶水原子 `G*`/`CG*` 与水 `W` 记 `unsupported_pseudoatom`；Meeko 0.9.0 类型表之外的类型是 `pdbqt_reconstruction_mismatch`。写出适配器本就拒绝胶水原子，此类字节只能来自别处。
- **R REMARK 记录。** 受损的数对关键字（存在但后面没有空格也没到行尾）记 `failed`，绝不算存在的记录；缺 `REMARK SMILES`、缺 `REMARK SMILES IDX` 或其无数对、或 PDBQT 原子未被 SMILES IDX 覆盖而缺 `REMARK H PARENT` 记 `insufficient_information`；畸形数对 token（奇数个、非整数、超过 15 位）、重复或不可解析的 SMILES 优先记 `failed`，即使另有记录缺失。
- **G 图。** 每条 REMARK SMILES 原子在 SMILES IDX 中恰出现一次、索引在 1..N 内、serial 在范围内，先验证再查任何原子；每个 SMILES 原子的元素等于其 AD4 类型的元素，芳香碳为类型 `A`、其他碳为 `C`；H PARENT 子项是氢类型且不在 SMILES IDX 中的原子，母项是不为氢的 SMILES 原子，一个母项的子项数不超过其在 SMILES 中的氢数；SMILES IDX serial 与 H PARENT 子项恰划分全部 PDBQT 原子；分子按 REMARK SMILES 图的 Kekulé 式以 PDBQT 序构建，形式电荷与同位素取自 SMILES；扭转树每条 BRANCH 连接两个成键原子；重建分子的每个氢恰在与 N、O、F、P、S 成键时类型为 HD/HS；分子是单一连通片段。
- **X 立体化学。** 由 PDBQT 坐标感知的手性中心与双键立体须等于 REMARK SMILES 的声明；不一致记 `failed` 加 `stereo_conflict`；REMARK 未声明的立体元素记录声明标签为 `null`，不是失败。

**Meeko 事实。** 从已安装的 0.9.0 源码探得：`REMARK SMILES` 是一条不折行的行，氢为隐式；`REMARK SMILES IDX` 的数对是（SMILES 原子序号，PDBQT serial），serial 在第二列；Meeko 为立体亚胺与同位素氢在该 SMILES 中保留显式 `[H]` 原子，重建因此按保留显式氢解析；H PARENT 对每个不是 SMILES 原子的 PDBQT 氢带一对，没有时写裸表头；被合并的氢不是 PDBQT 原子，只作为计数返回（SMILES 氢数减保留子项数），没有坐标。

**记录接缝。** 重建报告本身仍不是 `RECORD_SCHEMAS` 五种制备记录之一；M3.3.6（见 3.12）起它与七项互证报告作为 `LINK_RECORD_SCHEMAS` 的两个可选类别接入 `check_links`，并与配体准备及映射记录关联。

**实现。** 新库 `src/rnp/docking/rebuild.py`，由 `rnp.docking` 导出 `LigandRebuild`、`rebuild_ligand_from_pdbqt`、`REBUILD_REASON_CODES` 与 `REBUILD_STATUSES`。`LigandRebuild(status, reason_codes, record, molecule, notes, sha256)` 的 `record` 是通过新 Schema 校验的报告；`molecule` 是恰好一条 3D 构象、立体由坐标感知的 RDKit 分子，仅 `rebuilt` 时非 `None`；`sha256` 是输入字节的哈希。`rnp.structures.chem`（仍是唯一导入 RDKit 的模块）为此新增 `kekulized_copy`、`molecule_from_graph`、`smiles_stereo_copy`、`stereo_from_3d_copy`、`molecule_from_smiles_with_hydrogens` 与 `component_count` 六个原语。

**联合验收。** `tests/unit/dock_rebuild_acceptance.py` 把七个样例 × 四种 `merge_these_atom_types` 设置 = 28 格的重建报告字面量（哈希、计数、逐原子的类型/电荷/芳香性/合并氢、键表、立体元素、扭转树）固化为数据，在两个独立 WSL 进程中各观测一次；`tests/unit/test_docking_rebuild_acceptance.py` 逐格重放。每格都重建成功；PDBQT 字节与哈希不变（重建读取的就是 3.9 表中的同一批字节）。merge 列的 `none` 表示合并设置为 `[]`。

| 样例 | merge | PDBQT 原子 | 键 | 合并氢 | 形式电荷 | 立体元素数 | 规范 SMILES |
|---|---|---|---|---|---|---|---|
| 乙醇 | `["H"]` | 4 | 3 | 5 | 0 | 0 | `CCO` |
| 乙醇 | `["H","HD"]` | 3 | 2 | 6 | 0 | 0 | `CCO` |
| 乙醇 | `none` | 9 | 8 | 0 | 0 | 0 | `CCO` |
| 乙醇 | `["HD"]` | 8 | 7 | 1 | 0 | 0 | `CCO` |
| 氟乙醇 | `["H"]` | 5 | 4 | 4 | 0 | 1 | `C[C@@H](O)F` |
| 氟乙醇 | `["H","HD"]` | 4 | 3 | 5 | 0 | 1 | `C[C@@H](O)F` |
| 氟乙醇 | `none` | 9 | 8 | 0 | 0 | 1 | `C[C@@H](O)F` |
| 氟乙醇 | `["HD"]` | 8 | 7 | 1 | 0 | 1 | `C[C@@H](O)F` |
| 苯酚 | `["H"]` | 8 | 8 | 5 | 0 | 0 | `Oc1ccccc1` |
| 苯酚 | `["H","HD"]` | 7 | 7 | 6 | 0 | 0 | `Oc1ccccc1` |
| 苯酚 | `none` | 13 | 13 | 0 | 0 | 0 | `Oc1ccccc1` |
| 苯酚 | `["HD"]` | 12 | 12 | 1 | 0 | 0 | `Oc1ccccc1` |
| 丁烯 | `["H"]` | 4 | 3 | 8 | 0 | 1 | `C/C=C/C` |
| 丁烯 | `["H","HD"]` | 4 | 3 | 8 | 0 | 1 | `C/C=C/C` |
| 丁烯 | `none` | 12 | 11 | 0 | 0 | 1 | `C/C=C/C` |
| 丁烯 | `["HD"]` | 12 | 11 | 0 | 0 | 1 | `C/C=C/C` |
| 长链 | `["H"]` | 20 | 19 | 36 | 0 | 0 | `CCCCCCCCCCCC(=O)OCCCCCC` |
| 长链 | `["H","HD"]` | 20 | 19 | 36 | 0 | 0 | `CCCCCCCCCCCC(=O)OCCCCCC` |
| 长链 | `none` | 56 | 55 | 0 | 0 | 0 | `CCCCCCCCCCCC(=O)OCCCCCC` |
| 长链 | `["HD"]` | 56 | 55 | 0 | 0 | 0 | `CCCCCCCCCCCC(=O)OCCCCCC` |
| 刚性大环 | `["H"]` | 12 | 12 | 24 | 0 | 0 | `C1CCCCCCCCCCC1` |
| 刚性大环 | `["H","HD"]` | 12 | 12 | 24 | 0 | 0 | `C1CCCCCCCCCCC1` |
| 刚性大环 | `none` | 36 | 36 | 0 | 0 | 0 | `C1CCCCCCCCCCC1` |
| 刚性大环 | `["HD"]` | 36 | 36 | 0 | 0 | 0 | `C1CCCCCCCCCCC1` |
| 对照乳酸 | `["H"]` | 7 | 6 | 4 | −1 | 1 | `C[C@H](O)C(=O)[O-]` |
| 对照乳酸 | `["H","HD"]` | 6 | 5 | 5 | −1 | 1 | `C[C@H](O)C(=O)[O-]` |
| 对照乳酸 | `none` | 11 | 10 | 0 | −1 | 1 | `C[C@H](O)C(=O)[O-]` |
| 对照乳酸 | `["HD"]` | 10 | 9 | 1 | −1 | 1 | `C[C@H](O)C(=O)[O-]` |

十四个合成分子类（肟、吡啶、吡咯、乙酰胺、硫醇、氯乙烷、溴苯、乙基铵、磷酸、硝基、砜、羧酸、胍基，以及带 Flexibility Score REMARK 的无类型大环——七个样例不会产生的情形）也逐一重建成功，并以制备 SDF 分子作为测试对照比对。

**主审修订。** 验收前的主审评审发现首份实现的八处缺陷，均在本切片内修复，每处有回归测试：越界或负的 REMARK SMILES IDX 序号曾让原始 RDKit 异常逃逸；带显式 `[H]` 原子的合法 REMARK SMILES 曾因默认解析丢弃氢而失败；受损的 `REMARK SMILES IDX` 关键字曾被计为存在的记录并产出违反 Schema 的报告（字节翻转模糊测试发现了同一路径）；SMILES IDX 第一列重复的原子序号曾不被判为违规；branch 曾按 ENDBRANCH 闭合序而非 BRANCH 行序记录；HD/H 分型规则只覆盖 H PARENT 子项；多片段图未被拒绝；报告检查器未要求保留氢数等于键表中的氢邻居数。Schema 草稿在实现前经主审自检通过（三种状态各一个完整样例、35 组坏变异全部拒绝）。

**验证（2026-12-28，锁定 WSL：Python 3.12.16、Meeko 0.9.0、RDKit 2026.9.1）。** 主审独立核验：实现开始前写就的参照重建（与库无共享代码）在全部 28 格上与库报告一致（坐标、键级与芳香性、形式电荷、保留与合并氢、立体元素、扭转树）；制备 SDF 分子与每个重建分子一致（每个 PDBQT 原子即其 SDF 原子、在三位小数舍入内，相同的键、电荷与氢，相同规范 SMILES）；损坏文本语料（缺失或受损的 REMARK 记录、越界与重复序号、错误 SMILES、交换立体、伪原子与未知类型、畸形行、CRLF、非 ASCII、空与随机字节）恰好得到记载的状态与理由码；全部 28 份文本的字节翻转与截断从不抛异常、也从不产出无效的 `rebuilt` 报告；把 `molecule_from_sdf`、`sdf_bytes`、`read_setup_facts`、`write_ligand_pdbqt` 与 `build_atom_mapping` 补丁为抛异常后重建仍成功（不依赖任何制备侧调用）；两次重建给出相等的记录与分子。481 项检查在两个独立 WSL 进程中通过。测试：`tests/unit/test_docking_rebuild.py` 93 项（字面 PDBQT 文本，Windows 与 WSL 均运行）；`tests/unit/test_docking_rebuild_cells.py` 28 项（M3.3.3 网格的 28 格，仅 WSL）；验收夹具重放 35 项；十四个分子类 14 项（仅 WSL）；`tests/unit/test_dock_schema_agreement.py` 新增两项跨 Schema 测试（重建理由码是映射理由码的子集；`sha256` 的定义一致）。Meeko 测试按设计在 Windows 跳过、在锁定 WSL 环境运行；全量回归计数见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。

**边界。** 本节验收时七项互证（M3.3.5）与配体准备记录整合（M3.3.6）尚未开始：重建结果尚未与原 SDF 逐项比较，`AtomMapping.record` 仍为 `None`。（七项互证其后已由 3.11 的 M3.3.5 实现（未发布）；记录整合仍属 M3.3.6。）胶水原子（`G*`/`CG*`）与水模型（`W`）不受支持；`remarks.h_parent_present` 的含义（REMARK H PARENT 记录被找到，有无数对皆可）与原子映射记录的同名字段（存在数对）不同。重建出的分子只表示 PDBQT 字节本身足以在工具包内重组出内部证据一致的分子，不是结合证据，也不表示配体结合或得到验证。未确认任何 G11 科学取值（Q1–Q10 仍开放）；真实体系仍等待研究者确认的完整 G11 协议。

### 3.11 M3.3.5 七项互证（库）

截至 2026-12-28，M3.3.5 已在开发树实现并通过验收（验收记录见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)），未发布。本切片把已写出的准备记录、SDF 字节、PDBQT 字节、原子映射与独立重建结果逐项互相核对，每项保留自己的判定、原因码、差异与证据，不压成单一布尔值。仍是只有库：不写磁盘，没有命令，不引入 Vina，Windows 仅作探索（Q11-B），正式目标仍是 Linux/WSL2 x86_64 CPython 3.12；未选择任何 G11 科学取值（Q1–Q10 仍开放）。配体准备记录整合其后已由 3.12 的 M3.3.6 实现（本句为 M3.3.5 验收时点记录）。

**输入与绑定。** `cross_check_ligand(protocol, preparation, pdbqt, *, source_atoms=None, directory="cross_checks", pdbqt_path=None)` 先绑定再比较：经 `build_atom_mapping` 重推原子映射（准备记录快照、记录 SDF 字节与其哈希、写出 PDBQT 字节与 Meeko setup 事实的全部既有检查在此生效；冻结对照未给 `source_atoms` 时使用准备绑定的组分原子表），再对同一批 PDBQT 字节重新执行 `rebuild_ligand_from_pdbqt`，然后比较五方：来源结构（登记状态的 SMILES，或冻结对照的组分计数与净电荷）、制备记录中的事实、SDF 分子、PDBQT 的 ATOM 记录与独立重建报告。`evaluate_cross_check(protocol, preparation, mapping, rebuild)` 复核重建报告和外层状态、原因码、摘要，并将 SDF 实际哈希与重建报告中的 PDBQT 摘要分别对照映射文件引用；此接口不持有原始 PDBQT 字节，无法验证其来源。报告记录的是比较结果，不是绑定证明；再次核验须用记录的字节重新调用。

**三种判定。** [`schemas/dock_cross_check.schema.json`](../schemas/dock_cross_check.schema.json) 在任何代码之前写就（`schema_version` 1.0，未发布）。每个检查项、坐标比较与顶层 `status` 都分开记录 `passed`、`failed`、`not_evaluable`：`passed` 表示该项比较到的每一方都一致，且没有原因码与差异；`failed` 表示至少一项已评估的比较不一致（或独立重建自相矛盾、结构记录不可读），必须带本类原因码与非空差异；`not_evaluable` 表示需要的一方缺失（重建 REMARK 不足、电荷模型无法独立重算）且没有已评估的不一致，必须带原因码且无差异。顶层 `status` 仅在七项检查与坐标比较全部 `passed` 时为 `passed`，任一项 `failed` 为 `failed`，否则 `not_evaluable`；顶层 `reason_codes` 是各项与坐标比较原因码按 `dock_atom_mapping` 枚举顺序排序的去重并集。

**七项检查。** 检查名与 `dock_atom_mapping` 记录 `reconstruction` 的七个布尔同名对应（`stereo_match` 在此拼作 `stereochemistry_match`），每项的 `parties` 列出它比较的各方的固定顺序：

| 检查 | 比较 | 失败原因码 |
|---|---|---|
| `heavy_atom_graph_match` | 来源、SDF 与重建分子（经映射换成 SDF 原子空间）的重原子键图，及来源重原子的元素；映射行与 SDF 元素、PDBQT AD4 类型、重建原子元素一致；每个氢行的母原子在 SDF 中与它成键；扭转树每条 BRANCH 边都是 SDF 中两个 PDBQT 原子间的键 | `pdbqt_reconstruction_mismatch` |
| `bond_orders_match` | SDF 分子中两端都是 PDBQT 原子（重原子或保留氢）的每条键，按净化后的工具包键型与重建分子的键表逐对比较；连到合并氢的 SDF 键只计数 | `pdbqt_reconstruction_mismatch` |
| `aromaticity_match` | SDF 与重建分子的芳香原子、芳香键（换成 SDF 原子空间），以及 AD4 类型 `A` 的原子与 SDF 芳香碳原子 | `aromaticity_conflict` |
| `formal_charges_match` | 来源、制备记录、SDF 与重建分子的逐原子形式电荷与净电荷；仅当制备记录未声明允许净电荷变化时比较来源与 SDF | `pdbqt_reconstruction_mismatch` |
| `partial_charges_valid` | 写出电荷是否等于在 SDF 分子上重算的电荷模型值：协议 `gasteiger` 时用工具包 Gasteiger 电荷（PDBQT 原子的期望值为其 SDF 原子与并入氢的模型电荷之和），`zero` 时为 0；偏差上限为三位小数的半单位加浮点噪声（0.0005 + 1e-9）。Meeko 0.9.0 在算 Gasteiger 前会移除或改写 Mg、Ca、Mn、Fe、Zn、Se，含这些元素的配体无独立可重算的模型，记 `not_evaluable` 并附注 | `partial_charge_invalid` |
| `stereochemistry_match` | 从 SDF 坐标与从 PDBQT 坐标（重建分子）感知的立体标签、`REMARK SMILES` 声明的标签，均换成 SDF 原子空间；登记结构在制备记录 `stereo_preservation.status = preserved` 时还比较来源 SMILES 声明的标签，SDF 中来源未声明的立体原子记入 `source_undeclared`（只记录，不是失败）；记录写 `changed` 记失败，`not_assessed` 记不可评估 | `stereo_conflict` |
| `atom_counts_match` | 五方报告的计数汇总为十条固定恒等式（`sdf_atoms`、`heavy_atoms`、`sdf_hydrogens`、`source_hydrogens`、`pdbqt_atoms`、`pdbqt_polar_hydrogens`、`pdbqt_nonpolar_hydrogens`、`pdbqt_retained_hydrogens`、`merged_hydrogens`、`hydrogen_accounting`），逐条记录各方数值与 `equal`；另逐 PDBQT 原子比较映射氢行数与重建分子的保留＋合并氢数，不一致列入 `hydrogen_bookkeeping_mismatches` | `heavy_atom_count_mismatch`（重建失败或结构不可读时为 `pdbqt_reconstruction_mismatch`） |

**坐标比较。** 七项之外的 `coordinates` 对每个 PDBQT 原子比较写出坐标与它映射到的 SDF 原子的坐标（欧氏距离），最大值不得超过协议声明的 `tolerances.prepared_coordinate_angstrom`；超出记 `failed` 加 `coordinate_mismatch`，结构记录不可读记 `failed`（`compared_atoms` 为 0，偏差为空）。它不是七项之一，但参与顶层 `status` 与 `reason_codes`；其两个数值正是映射记录 `reconstruction` 的坐标字段。

**重建状态与不可评估的传播。** 独立重建 `failed`（字节自相矛盾或结构不可读）时，需要重建分子的六项检查记 `failed`（原因码并入重建的原因码与各自该类码），电荷与坐标仍按已读出的数据评估；重建 `insufficient_information` 时这六项记 `not_evaluable`（`missing_pdbqt_remark`），除非其余各方已有一致性差异则记 `failed`；结构记录不可读时电荷、坐标与原子计数记 `failed`，扭转树、AD4 芳香碳与 PDBQT 计数证据为空；`gasteiger` 模型无法重算时电荷项记 `not_evaluable`（`partial_charge_invalid`）并在报告 `notes` 写明原因。

**报告契约。** 报告必含 `files`（`ligand_sdf` 与 `ligand_pdbqt` 的路径与哈希，与重推映射一致）、`rebuild` 摘要（重建状态、原因码、字节哈希、工具包版本、结构与分子是否存在）、`charge_model`、七项 `checks`（各自 `verdict`、`parties`、`reason_codes`、`differences`、`evidence`）、`coordinates` 与 `notes`。`cross_check_record_problems(record, location)` 在 Schema 之外检查：整数位置的浮点、原因码枚举顺序与顶层并集、差异与注释的排序去重、计数与列表长度、键型直方图、恒等式数值与 `equal`、偏差与上限的算术、`files` 与 `rebuild` 哈希一致、坐标判定与容差；空列表表示报告内部一致。确认证据仍需对记录字节重跑。

**记录接缝。** `CrossCheck.reconstruction()` 返回映射记录 `reconstruction` 的九个键：七个布尔在对应检查 `passed` 时为真（`stereo_match` 取自 `stereochemistry_match`；`failed` 或 `not_evaluable` 一律为假，未评估从不记为通过），两个数值取自 `coordinates`。因此 `mapping.record_with(crosscheck.reconstruction())` 恰在全部检查与坐标比较通过时给出 Schema 合法的 `prepared` 映射记录。`build_atom_mapping` 仍不自行互证，`build_atom_mapping` 返回的 `AtomMapping.record` 仍为 `None`；完整映射记录与配体最终记录由 3.12 的 M3.3.6 整合库产出，重建与互证报告也已作为 `LINK_RECORD_SCHEMAS` 的可选类别接入 `check_links`。

**M3.3.5.1 一致性复核。** 复核器用报告中已有的证据核对图、键表、芳香性、形式电荷与部分电荷、立体标签、计数和坐标。索引按所属来源、SDF 或 PDBQT 空间解释。检查通过时，各方在可直接比较的字段上必须一致。失败报告允许保留造成该项失败的真实差异，缺失证据不得推断为通过。未发布的 Schema 1.0 收紧偏差非负及模型和的数值范围，无法转换为有限浮点数的整数在进入算术运算前按字段拒绝。

重建报告不自洽时，`evaluate_cross_check` 抛出 `InputError`。有效的失败或信息不足报告仍进入判定。测试刻意向内部比较函数注入单项差异，以独立核对每项判定。对报告本身的复核不能证明它和原始文件来自同一次运行，接入记录时仍需从原件重放。

**实现。** 新库 `src/rnp/docking/crosscheck.py`，由 `rnp.docking` 导出 `CHECK_NAMES`、`CHECK_VERDICTS`、`CrossCheck`、`cross_check_ligand` 与 `cross_check_record_problems`；`evaluate_cross_check` 在 `rnp.docking.crosscheck` 中供测试直接对比各方。`CrossCheck(record, mapping, rebuild, notes)` 的 `record` 是通过新 Schema 校验的报告，`mapping` 与 `rebuild` 是同一次调用的映射与独立重建结果。`rnp.structures.chem`（仍是唯一导入 RDKit 的模块）为此新增 `gasteiger_charges(molecule)` 一个原语（在副本上计算，不改输入）。本模块不导入 Meeko（有测试在子进程中确认）。输入结构问题（协议不符、状态或构象标识格式、缺少 SDF 字节、映射计数与行不一致、重建报告字段畸形、立体检查状态不合法等）抛 `InputError` 并指出字段；各方分歧只产出 `failed` 报告；自身报告通不过检查属库缺陷，抛 `RuntimeError`。

**Meeko 事实。** 0.9.0 的 ATOM 电荷列按 `%6.3f` 写出三位小数：28 格中写出电荷与在 SDF 分子上重算的模型电荷之差最大 4.996×10⁻⁴，恰在半单位舍入内；模型电荷之和等于净形式电荷（乳酸 −1，阳离子为 1，其余 0）。`charge_model = zero` 时 Meeko 直接给全部原子 0，不经 Gasteiger；`gasteiger` 时 Meeko 先经 `compute_gasteiger_charges` 的 `remove_elements`（移除 Mg、Ca、Mn、Fe、Zn，Se 改为 S）再计算，本库不复刻该内部处理，含这些元素的配体电荷项不可评估。逐原子电荷与键、立体标志一样，是工具包在 SDF 分子上重算得到的模型值，不来自 Meeko 内部对象。

**联合验收。** `tests/unit/dock_crosscheck_acceptance.py` 把七个样例 × 四种合并设置 = 28 格互证报告的规范 JSON（`json.dumps(report, sort_keys=True, separators=(",", ":"), ensure_ascii=False)` 编码为 UTF-8）的 SHA-256 与摘要字面量固化，在两个独立 WSL 进程中各观测一次、输出逐字节相同；`tests/unit/test_docking_crosscheck_acceptance.py`（33 项）逐格重放，核对完整报告摘要、摘要字面量、哈希绑定、重推映射、`record_with` 接缝、确定性、整体摘要与既有夹具哈希一致。28 格全部 `passed`，每项检查与坐标比较均 `passed`，`notes` 为空。

| 样例 | merge | 状态 | PDBQT 原子 | 重原子键 | 芳香原子/键 | 立体原子/键 | 合并氢 | 最大坐标偏差（Å） | 报告 SHA-256 前 16 位 |
|---|---|---|---|---|---|---|---|---|---|
| ethanol | `H` | passed | 4 | 2 | 0/0 | 0/0 | 5 | 0.000648 | `94c17943b7c4f717` |
| ethanol | `H+HD` | passed | 3 | 2 | 0/0 | 0/0 | 6 | 0.000648 | `e1fd716e8492af81` |
| ethanol | `none` | passed | 9 | 2 | 0/0 | 0/0 | 0 | 0.000648 | `2c265fd9c096cddc` |
| ethanol | `HD` | passed | 8 | 2 | 0/0 | 0/0 | 1 | 0.000648 | `5311e15c2a445a2c` |
| fluoroethanol | `H` | passed | 5 | 3 | 0/0 | 1/0 | 4 | 0.000600 | `9bdb1fcad3247d52` |
| fluoroethanol | `H+HD` | passed | 4 | 3 | 0/0 | 1/0 | 5 | 0.000600 | `22fe105d8e87f998` |
| fluoroethanol | `none` | passed | 9 | 3 | 0/0 | 1/0 | 0 | 0.000755 | `af7c6ad957c5259b` |
| fluoroethanol | `HD` | passed | 8 | 3 | 0/0 | 1/0 | 1 | 0.000755 | `83f44e499fe6e5fd` |
| phenol | `H` | passed | 8 | 7 | 6/6 | 0/0 | 5 | 0.000707 | `aecb20c6c865819b` |
| phenol | `H+HD` | passed | 7 | 7 | 6/6 | 0/0 | 6 | 0.000707 | `5acbd41a586e0ebb` |
| phenol | `none` | passed | 13 | 7 | 6/6 | 0/0 | 0 | 0.000755 | `6d0148a51380ba1a` |
| phenol | `HD` | passed | 12 | 7 | 6/6 | 0/0 | 1 | 0.000755 | `a84c11fc1ec5caa8` |
| butene | `H` | passed | 4 | 3 | 0/0 | 0/1 | 8 | 0.000424 | `e8f023c3751d66a4` |
| butene | `H+HD` | passed | 4 | 3 | 0/0 | 0/1 | 8 | 0.000424 | `2dfe5195b14cdafe` |
| butene | `none` | passed | 12 | 3 | 0/0 | 0/1 | 0 | 0.000671 | `a5bb2b5961ea556c` |
| butene | `HD` | passed | 12 | 3 | 0/0 | 0/1 | 0 | 0.000671 | `aec9c27cd4f9602d` |
| long chain | `H` | passed | 20 | 19 | 0/0 | 0/0 | 36 | 0.000735 | `6dd918a4d95b94f7` |
| long chain | `H+HD` | passed | 20 | 19 | 0/0 | 0/0 | 36 | 0.000735 | `06302b7235154166` |
| long chain | `none` | passed | 56 | 19 | 0/0 | 0/0 | 0 | 0.000866 | `a2f9bcb107ea2447` |
| long chain | `HD` | passed | 56 | 19 | 0/0 | 0/0 | 0 | 0.000866 | `c9e3cb0474689f02` |
| rigid macrocycle | `H` | passed | 12 | 12 | 0/0 | 0/0 | 24 | 0.000648 | `ebb4d89b013265c7` |
| rigid macrocycle | `H+HD` | passed | 12 | 12 | 0/0 | 0/0 | 24 | 0.000648 | `a613f919ccf10350` |
| rigid macrocycle | `none` | passed | 36 | 12 | 0/0 | 0/0 | 0 | 0.000707 | `962565b1319c7eef` |
| rigid macrocycle | `HD` | passed | 36 | 12 | 0/0 | 0/0 | 0 | 0.000707 | `ef15e8e6b0840310` |
| control lactate | `H` | passed | 7 | 5 | 0/0 | 1/0 | 4 | 0.000693 | `c2966decc033e58b` |
| control lactate | `H+HD` | passed | 6 | 5 | 0/0 | 1/0 | 5 | 0.000693 | `2646820291a389eb` |
| control lactate | `none` | passed | 11 | 5 | 0/0 | 1/0 | 0 | 0.000693 | `8dc3121c0903a150` |
| control lactate | `HD` | passed | 10 | 5 | 0/0 | 1/0 | 1 | 0.000693 | `e9454972c888106a` |

十四个合成分子类（与 3.10 相同：肟、吡啶、吡咯、乙酰胺、硫醇、氯乙烷、溴苯、乙基铵、磷酸、硝基、砜、羧酸、胍基与无类型大环）也逐一互证通过（`test_docking_crosscheck_classes.py` 15 项），并核对类相关证据：吡啶 6 个芳香原子、6 条芳香键、5 个 `A` 型碳，吡咯 5/5/4，溴苯 6/6/6；乙基铵与胍基净电荷 1、带电原子 `[[2, 1]]`，硝基乙烷 `[[2, 1], [4, -1]]`，磷酸净电荷 0；无类型大环带 Flexibility Score 仍通过。

**正反例回归。** `tests/unit/test_crosscheck.py`（30 项，Windows 与 WSL 均运行）以 RDKit 构造的合成分子（乙烷、苯、手性氟乙醇、含 Mg 单原子）与手写重建报告及映射替身测试比较逻辑：通过例与逐项单一变异（重原子元素、扭转树边、键型、芳香标志、净电荷、写出电荷偏差、重建立体标签、来源立体声明、记录立体状态、显式氢计数、氢记账、坐标偏差），重建不足与失败的传播，`gasteiger` 不可重算，零模型，记录检查器与 Schema 坏例，`reconstruction()` 与 `gasteiger_charges`。`tests/unit/test_docking_crosscheck.py`（10 项，仅 WSL）在真实写出的乙醇四格、冻结对照乳酸、绑定拒绝（记录、SDF、字节、阻断结果）与独立重建篡改上验证。`tests/unit/test_docking_crosscheck_paths.py`（14 项，仅 WSL）对真实格逐项篡改并核对失败传播、重建失败/不足路径与绑定拒绝。`tests/unit/test_dock_schema_agreement.py` 新增 4 项跨 Schema 测试（理由码子集、检查名与 `reconstruction` 布尔、共享定义、重建枚举）。

**主审修订。** 实现阶段主审自查并加固六处，均有回归测试：来源重原子元素此前只比对了与 SDF 的键图和计数、未比对元素，现按映射比较来源原子符号；氢行的母原子此前未核对是否真与 SDF 中的氢成键，现逐氢行核对；映射计数与映射行不一致时此前可能产出无效报告，现为 `InputError`；重建报告字段畸形（缺版本、原子字段缺失、分支越界、立体元素指向未知原子）此前可能抛 `KeyError`，现为指出字段的 `InputError`；立体检查状态枚举与状态/构象标识格式现于比较前校验。Schema 自检：九个好例全部接受，195 组坏变异拒绝 194 组（其余 1 组为特意保留的未触发变异）。

**验证（2026-12-28，锁定 WSL：Python 3.12.16、Meeko 0.9.0、RDKit 2026.9.1）。** 主审写就的独立参照互证脚本（不复用 `rnp.docking.crosscheck`：直接以原始 RDKit 在 SDF 分子上重算 Gasteiger 电荷、逐项取 SDF、映射、重建与来源事实）在全部 28 格上逐字段比较库报告：状态、原因码、文件引用、重建摘要、坐标比较、七项检查的判定、`parties`、原因码、证据与全部 10 条恒等式；0 处不一致；28 格摘要（每格规范 JSON 哈希及整体摘要 `689c7079…`）在两个独立 WSL 进程中相同；每格 `mapping.record_with(crosscheck.reconstruction())` 给出通过 Schema 的 `prepared` 映射记录。WSL 互证测试 120 项通过：`test_crosscheck.py` 30、`test_docking_crosscheck.py` 10、`test_docking_crosscheck_acceptance.py` 33、`test_docking_crosscheck_classes.py` 15、`test_docking_crosscheck_paths.py` 14 与 `test_dock_schema_agreement.py` 18（其中新增 4 项）；Windows 可运行的 `test_crosscheck.py` 与 `test_dock_schema_agreement.py` 在 Windows 上 48 项通过。全量回归计数见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。

**边界。** 互证只证明所检查的结构与映射关系在所给字节与记录之间成立：报告是这些字节与记录的函数，不是绑定证明，也不表示配体结合、有活性或得到验证。M3.3.6 记录整合其后已由 3.12 实现：`check_links` 通过 `LINK_RECORD_SCHEMAS` 接受七个可选记录类别（原五类 + 可选重建与互证报告），完整映射记录由整合库给出（`build_atom_mapping` 返回的 `AtomMapping.record` 仍为 `None`）。冻结对照的来源只绑定了组分原子表的 `(atom_id, element)` 行、原子计数与净电荷，逐原子形式电荷、键表与立体声明不在制备记录中，故来源比较只有净电荷与计数（逐原子电荷列表与来源立体证据为空）。含 Mg、Ca、Mn、Fe、Zn、Se 的配体在 `gasteiger` 下电荷项不可评估，`zero` 模型可评估。立体来源比较只在制备记录写 `preserved` 时进行；未声明的 SDF 立体只记录不失败。来源结构取自制备记录（而非独立解析原始结构文件），其一致性由映射构建绑定；报告内部一致不等于对原始字节的核验，复核须重新调用 `cross_check_ligand`。未进行真实体系准备；不引入 Vina；未确认任何 G11 科学取值（Q1–Q10 仍开放）。

### 3.12 M3.3.6 配体准备记录整合（库）

截至 2026-12-28，M3.3.6 已在开发树实现并通过验收（验收记录见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)），未发布。本切片仍是只有库：不写磁盘，没有命令，不引入 Vina，Windows 仅作探索（Q11-B），正式目标仍是 Linux/WSL2 x86_64 CPython 3.12；未选择任何 G11 科学取值（Q1–Q10 仍开放），未进行真实体系准备。新模块 `src/rnp/docking/integration.py`（由 `rnp.docking` 导出 `LigandIntegration`、`integrate_ligand_preparation`、`replay_ligand_integration` 与 `LINK_RECORD_SCHEMAS`）把配体准备、双索引原子映射、独立重建与七项互证整合成一致的 `prepared`/`blocked` 记录，并对绑定原件做哈希复核与完整证据重放。

**Schema 与 `check_links` 类别。** 修订均在未发布的 `schema_version` 1.0 内完成，Schema 先行于代码：

- `dock_ligand_preparation` 的 `$defs.reason_code.enum` 由 9 码扩为字母序的 19 码：原 9 个 M3.2 准备码加上原子映射/重建/互证词表中的另外 10 码（`output_missing` 与 `preparation_failed` 为两词表共享）。这样整合后的 `blocked` 配体记录能原样携带互证原因码，而不必压成笼统的 `preparation_failed`。`prepared` 仍要求 `reason_codes` 为空且 `outputs.ligand_pdbqt` 为非空文件引用（M3.2 的中间 `prepared` 记录仍由 `ligand.py` 的中间校验器允许 `ligand_pdbqt` 为 `null`），`blocked` 仍要求至少一个原因码且允许保留诊断输出（含已写出的 `outputs.ligand_pdbqt`）。
- `dock_atom_mapping` 的 12 码 `reason_code` 不变；`dock_cross_check` 的 `reason_code` 仍与之完全相等；重建报告 4 码与互证 12 码均为其真子集。四份 Schema 的 `description` 同步更新边界措辞（`check_links` 的跨记录比较、整合库的字节重放与后续磁盘文件核对分开表述，继续通过“不得把未来检查写成已实现”测试与元 Schema 校验）。
- `links.py` 新增 `LINK_RECORD_SCHEMAS`（原 `RECORD_SCHEMAS` 五种加上可选的 `dock_pdbqt_rebuild` 与 `dock_cross_check`，共 7 个可给键）。`RECORD_SCHEMAS` 保持原五元组不变，因此既有按 `RECORD_SCHEMAS` 遍历的调用与统一合成夹具不受影响；`check_links` 对未给的类别视为空序列，只给原五类时的行为与 M3.3.5.1 完全一致。`_protocol_problems` 跳过无 `protocol_id` 的重建报告，核对包括互证报告在内的其余记录。

**API 与记录形态。**

- `integrate_ligand_preparation(protocol, preparation, pdbqt, *, source_atoms=None, directory="mappings", pdbqt_path=None) -> LigandIntegration`：从绑定原件执行完整链路并返回整合结果。`preparation` 必须是该协议下 `prepare_conformer` 的原样返回（`prepared` 记录；M3.2 已 `blocked` 的记录拒绝整合，抛 `InputError`），`pdbqt` 必须是 `write_ligand_pdbqt` 对该准备的返回（`written` 或工具失败的 `blocked` 均支持）。
- `LigandIntegration`（frozen dataclass）字段：`ligand_record`（最终 `dock_ligand_preparation` 记录）、`mapping_record`（最终 `dock_atom_mapping` 记录）、`rebuild_record` 与 `cross_check_record`（`dock_pdbqt_rebuild` 与 `dock_cross_check` 报告；PDBQT 写出被阻断时二者均为 `None`）、`status`（`"prepared"` 或 `"blocked"`，与两份记录一致）、`cross_check_status`（`"passed"`/`"failed"`/`"not_evaluable"`，无 PDBQT 证据时为 `None`）、`rebuild_status`（`"rebuilt"`/`"failed"`/`"insufficient_information"`，无 PDBQT 证据时为 `None`）、`reason_codes`（与 `ligand_record["reason_codes"]` 相同的排序元组）与确定性 `notes`。方法 `.link_records()` 深拷贝返回 `check_links` 记录字典（含配体与映射两键，有报告时再加重建与互证两键）。
- `replay_ligand_integration(protocol, preparation, pdbqt, candidate, *, source_atoms=None, directory="mappings", pdbqt_path=None) -> LigandIntegration`：完整证据重放与防篡改核对（见下）。`candidate` 可为 `LigandIntegration` 实例，或恰好含 `ligand_record`、`mapping_record`、`rebuild_record`、`cross_check_record` 四键的映射；成功时返回新算出的干净 `LigandIntegration`。
- `AtomMapping` 的 `build_atom_mapping` 仍返回 `record=None`（构建器不伪造重建互证证据）；整合产出的完整映射记录在 `LigandIntegration.mapping_record`。`mapping.py` 新增公开方法 `AtomMapping.blocked_record(reconstruction, reason_codes)`，与 `record_with` 并列：产出 `status="blocked"` 记录，保留真实的行、正反向索引、计数、文件引用与 REMARK 事实（仅当理由码含 `missing_pdbqt_remark` 时把 `pdbqt_remarks` 记为 `None` 以满足 AM Schema 的反向条件规则）；`reconstruction` 为 `None` 或恰好九键且七项为严格 `bool`，最大偏差可为 `None` 或任意有限非负数（失败互证的偏差不受协议容差上限约束），声明容差非空时必须等于协议容差；`reason_codes` 去重后非空且属于 AM 12 码，按字母序排列。

**状态传递与阻断规则。** 配体准备与原子映射记录的 `status` 词表只有 `prepared`/`blocked`，互证的 `passed`/`failed`/`not_evaluable` 与重建的 `rebuilt`/`failed`/`insufficient_information` 则原样保留在各自报告中，并由 `LigandIntegration.cross_check_status`、`rebuild_status` 直接暴露，绝不因落到 `blocked` 而丢失三态语义：

| 上游结果 | 整合配体记录 | 整合映射记录 | `LigandIntegration` 状态字段 |
|---|---|---|---|
| PDBQT `written`，互证 `passed`（重建必为 `rebuilt`） | `prepared`；`outputs.ligand_pdbqt` 填入（与映射 `files`、互证 `files` 的 `path` 和 `sha256` 完全一致）；`reason_codes=[]` | `prepared`（`record_with` 生成，七布尔全真、两数值齐备）；`reason_codes=[]` | `status="prepared"`、`cross_check_status="passed"`、`rebuild_status="rebuilt"` |
| PDBQT `written`，互证 `failed` | `blocked`；`outputs.ligand_pdbqt` 作为诊断输出保留；`reason_codes=sorted(set(cc.reason_codes))` | `blocked`（`blocked_record` 生成；`reconstruction` 按各检查实际 verdict 保留 true/false 与坐标数值）；`reason_codes` 同上 | `status="blocked"`、`cross_check_status="failed"`、`rebuild_status` 为重建实际状态 |
| PDBQT `written`，互证 `not_evaluable` | `blocked`（未评估绝不升级为通过，也不伪造成匹配）；`reason_codes` 同上 | `blocked`；未评估项布尔为 `false` | `status="blocked"`、`cross_check_status="not_evaluable"`（与 `failed` 明确区分） |
| PDBQT 写出 `blocked`（Meeko 工具失败；重放状态与理由码均核对一致） | `blocked`（`outputs.ligand_pdbqt` 保持 `null`）；`reason_codes` 为 PDBQT 阻断码 | 最小合法 `blocked` 记录（`atom_counts=null`、`mappings=[]`、正反向索引/`pdbqt_remarks`/`reconstruction` 均为 `null`，`files.ligand_sdf` 保留原引用） | `status="blocked"`、`cross_check_status=None`、`rebuild_status=None`、`rebuild_record=None`、`cross_check_record=None` |

理由码不丢失且全部可跨 Schema 通过：互证非 `passed` 时其报告 `reason_codes` 必非空且属于 AM 12 码（亦属于扩展后的 LP 19 码）。阻断继续向下游传播：`check_links` 既有规则要求 `status="prepared"` 的任务必须关联到 `prepared` 的配体准备记录和原子映射记录，因此整合为 `blocked` 的配体或映射记录会被 `check_links` 拒绝用于 `prepared` 任务（有专门测试）。输入或环境问题（协议不符、记录快照不符、哈希不符、自洽性不符）一律抛 `InputError`，不转成 `blocked` 记录。

**原始文件哈希复核与完整证据重放。** `integrate_ligand_preparation` 的执行顺序为：

1. `validate_protocol` 校验协议并得 `protocol_id`；核对 `preparation.record_snapshot_sha256` 等于当前记录规范 JSON 摘要（就地修改过的记录拒绝），再跑 `preparation_record_problems(protocol, record, preparation.molecule)`（中间 Schema、`conformer_id` 重推、`ligand_state_id` 与 `net_charge` 按分子重推）并核对 `protocol_id` 与 `status == "prepared"`。
2. **字节哈希实算**：用 `hashlib.sha256` 对 `preparation.files["ligand_sdf"]` 实算摘要，必须等于 `outputs.ligand_sdf.sha256`；若 `outputs.crystal_reference` 非空（冻结对照），还须对 `preparation.files["crystal_reference"]` 字节实算并匹配其记录哈希。
3. **PDBQT 写出重放**：调用 `write_ligand_pdbqt(protocol, preparation)` 重跑写出；若结果为 `blocked`，要求状态、原因码、协议、配体状态、构象、SDF 摘要、Meeko 设置与版本以及残留的 REMARK、计数、原子类型和扭转数均与重放一致，PDBQT 字节及其摘要必须为空。无 PDBQT 文件引用的映射必须为 `blocked` 且 `reconstruction=null`；若为 `written`，要求 `pdbqt.pdbqt` 为 `bytes` 且与重放字节逐字节相等，实算字节 SHA-256 等于 `pdbqt.sha256` 与 `replayed.sha256`，并核对 `pdbqt` 的 `protocol_id`、`ligand_state_id`、`conformer_id`、`sdf_sha256` 绑定字段。
4. **互证与组装**：调用 `cross_check_ligand(protocol, preparation, pdbqt, source_atoms=..., directory=..., pdbqt_path=...)`——它内部再经 `build_atom_mapping` 重推映射（核对 Meeko setup 事实与 REMARK，并重放写出拒绝字节不符的 PDBQT）和 `rebuild_ligand_from_pdbqt` 从同一 PDBQT 字节独立重建；整合使用这次新算出的 `cc.mapping`、`cc.rebuild.record` 与 `cc.record` 组装记录（统一以 `cross_check_report["files"]["ligand_pdbqt"]` 填 `outputs.ligand_pdbqt`，三方引用天然一致；`directory`/`pdbqt_path` 的格式与路径冲突由 `build_atom_mapping` 以 `InputError` 校验）。公开入口不接受外部传入的互证报告覆盖（避免两阶段信任绕过）；内部纯组装函数 `_records_from_cross_check(protocol, prep_record, mapping, cross_check_report)` 仅供测试直接驱动真实的 `failed`/`not_evaluable` 报告验证状态传递。组装后的记录必须通过完整 Schema、`atom_count_problems` 与 `links._ligand_evidence_problems`（共享跨记录规则，见下；无任何字符串豁免或问题过滤），否则按库 bug 抛 `RuntimeError`。

`replay_ligand_integration` 不信候选对象的快照身份或报告自检（即使传入的 `LigandIntegration` 实例内部 dict 被就地改过一个文本字段也会被抓出）：它先完整重跑上述 `integrate_ligand_preparation`，再把四份候选记录与刚算出的记录逐叶比较。相等判定基于规范 JSON（`sort_keys=True`、`allow_nan=False`），因此 `True` 与 `1`、`1` 与 `1.0`、`-0.0` 与 `0.0` 均不相等；缺键、多键、长度差异逐字段报告，NaN 或不可 JSON 编码的值转为差异字符串而不逃逸原始异常；每份记录最多报告 50 条叶差异并附精确剩余条数，全部问题排序一次抛 `InputError`。这直接落实 M3.3.5.1 的准入条件——报告来源序号是否真属原件、填写容差是否确为协议值、报告是否被替换为另一份内部自洽的版本，都不能靠报告自检回答，而由绑定原件的完整重放核对。

**M3.3.6.1 重放边界。** 对象形式的候选还须核对 `status`、`cross_check_status`、`rebuild_status`、`reason_codes` 与 `notes`。四记录字典没有这些外层字段，仍逐叶复核四份记录。超出有限浮点范围的整数在 Schema 诊断或差异格式化之前按字段拒绝，调用者收到 `InputError`。

**`check_links` 跨记录规则（含重建与互证报告）。** 对提供了 `dock_pdbqt_rebuild` / `dock_cross_check` 的记录集，`check_links` 在原有五类规则之外检查（共用内部函数 `_ligand_evidence_problems`）：

- 两份报告各自先通过严格 JSON 数值与完整 Schema 校验，并分别运行 `rebuild_record_problems` 与 `cross_check_record_problems` 报告内部一致性检查。
- 工具与协议绑定：互证 `protocol_id` 等于协议派生标识（走 `_protocol_problems`），`charge_model` 等于协议 `preparation.meeko.charge_model`，`coordinates.declared_coordinate_tolerance_angstrom` 等于协议 `tolerances.prepared_coordinate_angstrom`；重建与互证摘要的 `toolkit_version` 等于协议 `tool_versions.rdkit.version`（重建报告另核对互证摘要中的 `toolkit_version`）。
- 键、路径与哈希：互证键 `(ligand_source, ligand_state_id, conformer_id)` 唯一，且恰好对应一条配体准备记录与一条原子映射记录；`cc.files.ligand_sdf` 与 `cc.files.ligand_pdbqt` 的 `path` 和 `sha256` 分别等于配体 `outputs` 对应项（后者为 `null` 即拒绝），且 `cc.rebuild.pdbqt_sha256 == cc.files.ligand_pdbqt.sha256`。同一记录集内重建报告 `pdbqt_sha256` 不重复；配体列表非空时每份重建报告的 `pdbqt_sha256` 必须匹配至少一条配体的 `outputs.ligand_pdbqt.sha256`。
- 重建报告配对与摘要：每份互证记录必须至少有一份按 `pdbqt_sha256` 配对的 `dock_pdbqt_rebuild` 报告提供在记录集中；对每个配对报告核对 `status`、`reason_codes`（精确列表相等）、`toolkit_version` 与互证 `rebuild` 摘要一致，以及 `molecule is not None` == `molecule_present`、`structure is not None` == `structure_present`。
- `reconstruction` 九键与互证推导值逐键严格相等（七个布尔严格 `type` 为 `bool` 的相等比较，两个数值来自互证 `coordinates`）。
- 状态与理由码传播：互证 `passed` 要求映射与配体记录均为 `prepared`；互证 `failed` 或 `not_evaluable` 要求映射与配体记录均为 `blocked`，且 `set(cc.reason_codes)` 为两者 `reason_codes` 的子集（允许映射或配体另有自己的附加阻断码，但不得漏掉互证码）。
- 跨记录计数（补齐 M3.3.3 起留下的 PDBQT 侧跨记录计数核对）：映射 `atom_counts` 的 8 个计数与 `mappings` 行数逐项等于互证 `atom_counts_match.evidence.mapping` 中的对应值；`structure_present` 为真时 `coordinates.compared_atoms == atom_counts.pdbqt_atoms`；`explicit_hydrogen_count` 非空时与互证证据中的 `record.explicit_hydrogen_count` 比较。配体准备记录本身不重复新增 PDBQT 侧计数字段。

**M3.3.6.1 跨记录核对。** 当映射、重建与互证报告唯一配对时，比较两侧的 REMARK 值、数对顺序、AD4 类型、元素及氢归属。映射中的 H PARENT 存在标志表示有实际数对，重建记录还会区分裸表头。按来源到 SDF 及 PDBQT 到 SDF 的真实索引转换，核对来源图、扭转分支、重建键表、芳香性、形式电荷和立体标签。从重建原子记录复算部分电荷数量、极值和总和。合法失败允许保留检查所指出的差异。

`check_links` 不读取 SDF 坐标。仅修改重建坐标且未改变立体构型时，报告仍可能内部一致。要确认原始坐标或发现多份记录同步改写，须将绑定的协议、准备结果和写出结果交给 `replay_ligand_integration`。

边界不变：`check_links` 仍只读比较记录，不读磁盘、不重算化学、不证明文件内容与哈希相符。M3.1 既有规则要求冻结对照配体记录必须在同一记录集中匹配某条受体记录的 `native_control` 行；`LigandIntegration.link_records()` 只含配体侧记录，调用者对冻结对照做完整 `check_links` 时应把受体记录（及盒子、任务记录）一并放入 `records`（整合内部自检使用不含受体规则的共享函数 `_ligand_evidence_problems`，不豁免任何返回的问题字符串）。

**联合验收。** 验收夹具 `tests/unit/dock_integration_acceptance.py` 共 29 行，每行都写入完整的字面量输入（`kind`、`smiles`、`structure_id`、`embedding_seed`、`ligand_changes` 与含 `merge_these_atom_types` 的 `meeko_changes`），因此审阅者无需查 `SAMPLES` 即可逐行重放。28 个网格格（七个合成玩具样例 × 四种 `merge_these_atom_types`）全部整合为 `prepared`；另加 1 个真实端到端 `not_evaluable` 格：

| 格 | 协议电荷模型与合并 | 互证状态 | 重建状态 | 整合 `status` 与理由码 |
|---|---|---|---|---|
| 七样例 × 四合并设置（28 格；乙醇/氟乙醇/苯酚/丁烯/长链/刚性大环/冻结乳酸） | 各格原样例协议，`merge` ∈ `["H"]`、`["H","HD"]`、`[]`、`["HD"]` | 全部 `passed`（七项与坐标全过） | 全部 `rebuilt` | `prepared`，无原因码 |
| 真实特殊元素格 `[Mg+2]`（`STR0099`、seed 101、SMILES `[Mg+2]`） | `charge_model="gasteiger"`、`merge=["H"]` | `not_evaluable`（六项 `passed`，仅 `partial_charges_valid` 为 `not_evaluable`） | `rebuilt` | `blocked`，理由码 `["partial_charge_invalid"]` |

`[Mg+2]` 说明为什么 `gasteiger` 特殊元素有真实端到端的 `not_evaluable`：Mg²⁺ 离子本身被 Meeko 正常写出 PDBQT 并重建成功，但部分电荷无法独立重算模型，故互证部分电荷项 `not_evaluable`，其余六项通过（`reconstruction` 呈现 6 个 `true`、1 个 `false` 的混合结果），配体与映射记录随之阻断——且该阻断结果本身通过 `replay_ligand_integration` 完整重放核验，证明阻断是原件的确定性产物而非篡改。

夹具记录每行四份报告与 SDF/PDBQT 字节的规范 JSON 哈希和总摘要 `OVERALL_SHA256 = 1d1169f914867e44b8b6978dadeb584d67343600d240cc87c0c55f2e59ec708b`（按夹具行顺序对 29 个摘要 dict 的规范 JSON 列表取 SHA-256）。两个独立 WSL 进程各观测一次，JSON 输出逐字节相同；重放测试 `tests/unit/test_docking_integration_acceptance.py` 33 项只用夹具字面量重放协议、准备、PDBQT 与整合，逐格核对六个哈希与状态，核对总摘要、与 `dock_pdbqt_samples` 及 M3.3.5 互证夹具的跨夹具哈希一致性、每格完整重放验证与一处理由文本篡改的重放拒绝。

**主审修订。** 本轮由两个独立实现分工 分工（`links.py` + `blocked_record` 与 `integration.py` 各自独立文件），主审 审查发现并已修复两处：一是整合库初版实现的内部自检在 `check_links` 抛错后按字符串过滤掉“冻结对照缺少受体行”这一条 M3.1 问题文本（`_TOLERATED_SELF_CHECK_PROBLEM`），属于按字符串豁免的静默恢复点——现改为从 `links.py` 提取共享函数 `_ligand_evidence_problems`（含协议、映射、报告自检与重建/互证跨记录规则，不含受体/盒子/任务规则），`check_links` 与整合内部自检共同调用它，零豁免；对外 `check_links` 仍完整执行 M3.1 受体绑定规则，乳酸等冻结对照的配体侧包单独调 `check_links` 会如实报受体记录缺失（有测试断言）。二是确认非法 `directory`/`pdbqt_path` 参数已由 `build_atom_mapping` 抛 `InputError` 拒绝，并在主审路径测试中显式覆盖（含路径与 SDF 冲突），不会漏成库 bug 的 `RuntimeError`。

**正反例回归。** 新增与扩展测试（全部用合成样例，Meeko 依赖文件在 Windows 按 `pytest.importorskip("meeko")` 整文件跳过，在 WSL 锁定 `dock` 环境全量实际执行）：

- `tests/unit/test_docking_integration.py`（12 项，Windows 与 WSL 均运行）：纯合成映射与经真实 `evaluate_cross_check` 产生的报告驱动 `_records_from_cross_check`（`passed`/`failed`/`not_evaluable` 状态传递、混合布尔与空偏差、理由码传播、不改入参）、规范 JSON 叶差异（`True`/`1`、NaN、50 条截断）与子进程 `import rnp.docking.integration` 不导入 Meeko 检查。
- `tests/unit/test_docking_integration_real.py`（28 项，仅 WSL）：真实链路的通过样例、乳酸显式 `source_atoms`、确定性、真实 `[Mg+2]` `not_evaluable` 端到端阻断与重放确认、九类绑定/字节/记录篡改拒绝、七项能通过自身自检但被完整重放拒绝的篡改、畸形 candidate、`failed` 组装接缝与四记录 `check_links` 包、向 `prepared` 下游任务的阻断传播，以及单独的 `check_links` 受体绑定核对。冻结对照下内部自检不带任何豁免，单独对乳酸配体侧包调 `check_links` 会因缺少受体记录而拒绝。
- `tests/unit/test_docking_integration_acceptance.py`（33 项，仅 WSL）：29 行逐格字面量重放、总摘要、夹具完整性与跨夹具一致性、确定性。
- `tests/unit/test_docking_integration_paths.py`（6 项，仅 WSL，主审补写）：非法 `directory`/`pdbqt_path` 抛 `InputError`、自定义路径三方一致与不同目录重放拒绝、`zero` 电荷模型整合、受控模拟 PDBQT `blocked` 分支（含 `replay` 对该分支的验证与篡改拒绝）、`LigandIntegration` 内部 dict 就地篡改被重放抓出、冻结对照错误显式 `source_atoms` 拒绝。
- `tests/unit/test_docking_links_integration.py`（46 项，仅 WSL）：7 类 `check_links` 规则、`blocked_record` 正反例与各跨记录篡改反例；`tests/unit/test_dock_schema_agreement.py` 由 18 项增至 22 项（新增 4 项：LP 理由码并集覆盖、7 个 `LINK_RECORD_SCHEMAS` 元 Schema 与共享 `sha256` 定义、LP 扩展理由码与 AM 混合 `reconstruction` 正反例）。加上原有 `test_docking_links.py`、`test_dock_link_guards.py`，WSL 定向 8 个文件共 341 项通过、0 跳过。

**独立核验。** 主审 另写独立参照核验脚本（放在仓库外的临时目录，不作为测试替身或库依赖；期望计算不调用 `integration.py` 或 `links.py`）：直接对 `preparation.files` 原始字节用 `hashlib` 求摘要、用原始 `rdkit.Chem.MolFromMolBlock`（`removeHs=False`）解析记录的 SDF 字节求原子/重原子/氢原子数与形式净电荷、按固定列（`ATOM` 行 79 列，serial 在 `[6:11]`，电荷在 `[68:76]`）解析 PDBQT 文本核对 PDBQT 原子数、serial 连续性与写出电荷和（Gasteiger 非特殊元素下写出电荷和与形式净电荷之差不超过 `0.0005 × pdbqt_atoms` 的逐原子舍入界）、独立重建四方标识/文件引用/9 键 `reconstruction`/状态与理由码传播、从映射行重推正向索引并检查反向索引对全部 SDF 行的精确划分（每个非合并行索引与各合并氢索引合起来恰为 `0..sdf_atoms-1` 各一次且 PDBQT 索引与行一致），并在 29 格上全部通过、0 问题。两个独立 WSL 进程各跑一遍，输出 JSON 逐字节相同，总摘要即 `1d1169f9…`。独立防篡改脚本对 69 项精心构造的篡改（四份候选记录的字段与类型篡改、畸形 candidate 容器、SDF/PDBQT 原件字节与属性篡改、记录就地改种子、跨配体交换记录或报告、漏给重建报告、冻结对照 `not_evaluable` 包丢码/翻 verdict/强改 `prepared` 等）逐项施加，并在施加前断言候选规范 JSON 真的改变（防空操作变异）：**69 项全部被拒绝、0 项被接受、0 个非 `InputError` 异常逃逸**；其中 7 项对重建或互证报告的篡改能通过该报告自身的 `rebuild_record_problems` 或 `cross_check_record_problems` 自检器，仍全部被 `replay_ligand_integration` 抓出。独立核验脚本首轮曾有两处脚本自身问题（引用不存在的常量/字段名、漏写 `main()` 调用导致空跑退出 0），均由主审以退出输出为空或导入报错识别并修正后重跑，最终结果以非空输出为准。

**验证（2026-12-28，锁定 WSL：Python 3.12.16、Meeko 0.9.0、RDKit 2026.9.1、R 4.5.2）。** WSL 定向 8 个文件 341 项通过、0 跳过、0 失败（49.45 秒，与全量回归不相加）；Windows 上可运行的 `test_docking_integration.py`（12 项）与 `test_dock_schema_agreement.py`（22 项）全部实际执行，四个依赖 Meeko 的新测试文件在 Windows 按设计整文件跳过并已在 WSL 实跑。`uv run ruff check` 通过。全量回归计数见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。

**边界。** 整合与重放核对的是内存中的记录与精确字节：不写磁盘，不证明路径指向的磁盘文件存在或内容相符（磁盘写出与文件核对属 M3.6），不证明晶体参照之外的原始 mmCIF 或注册表原件未被改动（配体准备阶段已绑定状态 ID、结构快照与协议 ID，注册表快照内容本身不在本切片重读）。`check_links` 对冻结对照仍要求同集提供受体记录；映射 `pdbqt_remarks` 在含 `missing_pdbqt_remark` 的 `blocked` 记录中按 Schema 记为 `None`。PDBQT `blocked` 整合分支的测试以受控 monkeypatch 模拟 Meeko 工具失败返回值来固定路径，真实运行中该分支由 `write_ligand_pdbqt` 的实际工具失败触发；重建或互证的 `insufficient_information` 若出现在成功映射之后的情形受映射自身 REMARK 前置校验约束，真实可到达的互证非通过代表是 `[Mg+2]` 这类 `not_evaluable`（`failed` 传播通过真实 `_compare_parties` 报告驱动测试覆盖）。互证和整合只证明记录间的结构与映射关系在所给字节与协议下自洽且可重放，不是结合证据，也不表示配体结合、有活性或得到验证。未引入 Vina；未预填任何 G11 参数（Q1–Q10 仍开放）；真实体系仍等待研究者确认的完整 G11 协议。

### 3.13 M3.4.1 受体准备合成契约

2026-12-29，开发树已实现，未发布。A–G 的适用范围见[项目规划](project-plan.zh-CN.md#73-m3-受体与配体准备)。本节仅验证调用方提供的合成记录，不接收真实准备授权，不生成文件。

- `validate_protocol` 对协议内的规则引用统一检查。同一 `(rule_id, rule_version)` 只能绑定一个 `content_sha256`。更换版本须重新派生协议 ID。不同规则可使用相同字节。
- `check_links` 先做单条记录的语义检查（`rnp.docking._receptor_decisions`）：链实例、组分重复与冲突、残基双向定位、替代构象选择、输出路径和理由码顺序，错误以 `receptor[receptor_id/assembly_id]` 定位。随后按协议强制链策略（`declared_receptor_chain_only` 只保留声明链）和 `remove_all`/`retain_all` 组分策略；协议禁止缺原子或修饰残基时，对应记录只能阻断。Schema 只允许缺重原子残基 `retained` 或 `blocked`（删除不可表达），`missing_atoms` 只接受重原子命名，氢拼写与 `HG` 这类金属拼写均被拒绝（离子是独立的组分实例），非标准残基模板必须非空白。通用 Schema 仍可表达历史合成记录的 `retained`，单独通过 Schema 不足以用于 M3.4。
- `rnp.docking.validate_receptor_contract(protocol, record, *, rule_bytes)` 先运行上述校验，再限定 `synthetic_fixture`、完整显式组装体、逐组分及逐残基替代构象决定和缺重原子阻断。调用方按 `(rule_id, rule_version)` 以映射提供所有非空受体规则的原始 bytes。漏项、额外项、空内容、非 bytes 或摘要不符均拒绝。准备成功的 PDB 与 PDBQT 不能引用相同字节。
- 合法的 `blocked` 与 `prepared` 都返回已核对的协议 ID，调用方必须另查状态。无效契约抛出 `InputError`。规则哈希只证明字节匹配，不解释模板或证明组装体、组分和原子清单完整。冻结结构、决定重放、模板解释及双输出互证由 M3.4.2–M3.4.7 分步实现。

### 3.14 M3.4.2 冻结结构与显式组装体枚举

2026-12-29，开发树已实现，未发布。A–G 的适用范围与切片顺序见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。本切片只从完整冻结并复核的获取目录枚举一个显式组装体的蛋白链与非蛋白实例；不准备受体，也不生成组分取舍、缺重原子或替代构象决定。实现位于 `rnp.docking.assembly`，由 `rnp.docking` 导出 `ASSEMBLY_WANTED`、`ASSEMBLY_REASON_CODES`、`PROTEIN_ENTITY_TYPES`、`AssemblyEnumeration`、`enumerate_assembly` 与 `enumerate_admitted_assembly`。

**mmCIF 读取契约。** 结构读取复用自研 `rnp.receptors.mmcif.read_mmcf`，不引入 Gemmi 读取路径或新依赖。公开常量 `ASSEMBLY_WANTED` 声明本切片消费的七类 mmCIF 类别与标签；传入读取器前，标签统一转为小写。

| mmCIF 类别 | 声明标签 | 用途 |
|---|---|---|
| `entry` | `id` | 已知时与所选 PDB ID 比较，忽略大小写 |
| `entity` | `id`、`type` | 建立实体到类型的映射并识别蛋白实体 |
| `struct_asym` | `id`、`entity_id` | 将组装体列出的 `label_asym_id` 映射到实体 |
| `pdbx_struct_assembly` | `id`、`details`、`method_details`、`oligomeric_details`、`oligomeric_count` | 要求所选 `assembly_id` 至少有一行；本切片只用其存在性 |
| `pdbx_struct_assembly_gen` | `assembly_id`、`oper_expression`、`asym_id_list` | 选择该组装体的生成行、对称运算表达式与实例清单 |
| `pdbx_struct_oper_list` | `id`、`type`、`name`、`symmetry_operation` | 要求恰有一行 `id=1` 且类型为 `identity operation` |
| `atom_site` | `group_PDB`、`label_comp_id`、`label_asym_id`、`label_entity_id`、`auth_asym_id`、`pdbx_PDB_model_num` | 核对实例身份、坐标存在性、组分与模型数 |

`open_acquisition(directory)` 先对整个冻结目录对照 `acquisition_record.json` 复核所有文件哈希，并要求记录状态为 `complete`。`acquisition.item(pdb_id, accession)` 再逐文件复核该条目哈希，核对 mmCIF 块名和三份 JSON 记录；随后 `_structure_block` 重新读取结构文件原始字节，实算并比对 SHA-256，按 UTF-8 解码并用 `ASSEMBLY_WANTED` 解析，再核对 `data_` 块名（忽略大小写）以及存在且非 `?`/`.` 的 `_entry.id`（忽略大小写）。目录或文件篡改、非 UTF-8、畸形 mmCIF、块名或条目身份不符均直接抛出 `InputError`。

**组装体与实例枚举。** `_pdbx_struct_assembly` 与 `_pdbx_struct_assembly_gen` 都必须存在给定 `assembly_id` 的行，否则记 `assembly_drift`。`_operation_facts` 要求每个生成行都带 `oper_expression` 列；生成行列表为空或任一生成行缺该列时，记 `assembly_drift` 并提前返回 `oper_expressions=[]` 与 `requires_symmetry_expansion=False`，不把缺列默认为 `.`。未提前返回时，表达式为空串或含任意空白字符（包括解析后的 `' 1 '`）记 `assembly_drift`，提示表达式须为 `non-blank single tokens`；`oper_expressions` 只保留非空且无空白字符的记号，因此非法字符串不会写入 Schema 的 `^\S+$` 字段。恒等操作行合格时，纯空白格式损坏只产生 `assembly_drift`，`requires_symmetry_expansion` 仍为 `False`。其余非 `1`/`.` 的合法无空白记号（如 `(1)`、`(1)(2-2)`、`P`）令 `requires_symmetry_expansion=True` 并产生 `symmetry_expansion_required`。`_pdbx_struct_oper_list` 必须恰有一行 `id == "1"` 且其 `type == "identity operation"`；类别缺失、没有 `id=1` 行、存在多行 `id=1` 或类型不是恒等操作都令 `requires_symmetry_expansion=True` 并产生 `symmetry_expansion_required`，诊断中包含 `oper_list id '1' rows N`。`asym_id_list` 按逗号拆分，忽略空白项与 `?`/`.` 记号后去重并按字典序排序；整行没有可用实例时记 `assembly_drift`。

列出的实例必须能在 `_struct_asym` 中解析到实体，且该实体存在于 `_entity`。实例不在 `_struct_asym` 时报 `label_asym_id 'Q' is not in _struct_asym`；在 `_struct_asym` 中但实体不在 `_entity` 时报 `label_asym_id 'A' has entity_id '1' which is absent from _entity`；两者均记 `unknown_assembly_instance`。`_entity` 的已知 ID 须匹配 `^[0-9]+$`，其 `type` 须已知且无首尾空白；`_struct_asym` 的已知链号须匹配 `^[A-Za-z0-9]+$`，其 `entity_id` 须为非空纯数字。重复 ID、非数字实体号、非法链号、非法 `_struct_asym.entity_id`，以及未知（含空串、纯空白、`?`/`.`）或带首尾空白的 `_entity.type` 均记 `instance_identity_conflict`，对应行不进入映射；实体类型未知时该实体也不会被静默归入 `other_instances`（若被组装体引用还会同时记 `unknown_assembly_instance`）。

对每个实体已知的列出实例，atom 行的 `label_asym_id` 是定位键：任意一行缺失、为 `?`/`.`、纯空白或不匹配 `^[A-Za-z0-9]+$` 均立即抛出 `InputError`，不跳过该行，也不误作实例无坐标。若 `_atom_site` 没有该 `label_asym_id` 的任何行，只记 `assembly_instance_without_coordinates` 并跳过其余实例身份检查，不连带产生 `instance_identity_conflict`；这种无坐标蛋白实例也不参与后续 `auth_asym_id` 共用检查。只要存在 atom 行，每行 `label_entity_id` 都须匹配 `^[0-9]+$` 且等于 `_struct_asym.entity_id`，否则记 `instance_identity_conflict`。实体类型恰为 `PROTEIN_ENTITY_TYPES` 所列 `polypeptide(L)` 或 `polypeptide(D)` 时归为蛋白实例：必须有 `ATOM` 行，所有 `ATOM` 行的 `auth_asym_id` 须匹配 `^[A-Za-z0-9]+$` 并恰有一个相异值，无 `ATOM` 行也记冲突；非蛋白实例每行的 `label_comp_id` 须已知、非空白且无首尾空白（无额外字符集限制），汇总后的 `comp_ids` 去重并按字典序排序。在形成的 `protein_rows` 中，不同蛋白实例共用同一 `auth_asym_id` 仍记 `instance_identity_conflict`。

`model_count` 在无模型号列或 `_atom_site` 零行时为 1；有模型号列时，任何 atom 行出现非正整数记号都抛出 `InputError`，相异值大于 1 时阻断为 `multiple_models`。`assembly_instances`、`protein_chains`、`other_instances` 及其 `comp_ids` 均按确定性键排序。

**链策略与声明核对。** `declared_chains` 若提供，必须是映射序列，每行恰含 `entity_id`、`label_asym_id` 与 `auth_asym_id` 三个合法字符串字段，且不得重复声明同一三元组；形状错误、重复或非序列输入抛出 `InputError`。在 `declared_receptor_chain_only` 与 `all_assembly_protein_chains` 两种策略下，每条声明都必须精确匹配某个蛋白实例的 `(entity_id, label_asym_id, auth_asym_id)`，否则记 `declared_chain_absent`。`declared_receptor_chain_only` 还要求声明列表非空（否则 `InputError`），其 `retained_protein_chains` 只取声明命中的蛋白实例；`all_assembly_protein_chains` 则保留全部蛋白实例。没有蛋白实例或最终没有保留链时记 `no_retained_protein_chain`。返回的保留链行只含 `entity_id`、`label_asym_id`、`auth_asym_id`，与 `dock_receptor_preparation` 的保留链行形状一致；组装体记录通过 M3.4.7 接入 `check_links`。

**返回值、状态与 Schema。** `enumerate_assembly` 返回冻结数据类 `AssemblyEnumeration(record, problems)`，其 `.status` 读取记录状态，`.retained_chains` 按记录顺序返回保留链元组。`dock_assembly_enumeration` 1.0 是独立、闭合的新 Schema：18 个顶层字段全部必填，`additionalProperties: false`，未接入 `RECORD_SCHEMAS` 或 `LINK_RECORD_SCHEMAS`，因此不参与 `check_links`。无问题时状态为 `enumerated`、`problems == ()`、`reason_codes` 为空且至少保留一条蛋白链；有问题时状态为 `blocked`、`reason_codes` 为下列 8 个理由码的排序去重集合，`protein_chains`、`retained_protein_chains` 与 `other_instances` 三数组清空，但保留实际观察到的 `model_count`、`requires_symmetry_expansion`、`oper_expressions` 及只含实体已知实例的 `assembly_instances`。理由码完整集合为 `assembly_drift`、`assembly_instance_without_coordinates`、`declared_chain_absent`、`instance_identity_conflict`、`multiple_models`、`no_retained_protein_chain`、`symmetry_expansion_required`、`unknown_assembly_instance`。`problems` 排序去重，每项带 `assembly[{pdb_id}/{assembly_id}]: ` 前缀；返回前用 `validate_document` 自检 Schema。

参数、协议与输入身份错误直接拒绝：`assembly_id` 必须匹配 `^[^\s](?:[^\t\r\n]*[^\s])?$`，空串、首尾空格或制表符、以及包含 `\n`、`\r`、`\t` 均抛出 `InputError`；非法 `pdb_id`、形状错误或重复的 `declared_chains`、`declared_receptor_chain_only` 未提供声明行也抛出 `InputError`。`validate_protocol` 本身抛出 `InputError`。对构建后的记录，`validate_document` 抛出的 `ConfigError` 由 `_record` 捕获并包装为 `InputError` 抛出，公开函数不会向调用方泄漏 `ConfigError`。身份定位键或文件身份损坏属于输入文件解析失败，直接抛出 `InputError`，包括 atom 行 `label_asym_id` 缺失/非法、mmCIF 块名不符、目录或结构文件哈希不符、非 UTF-8 及畸形 mmCIF；组装体或实例层面的不一致则返回结构化 `blocked` 记录及理由码，包括生成行或组装体缺失、实例无坐标、多模型、需对称展开、未知实例、身份/组分/作者链冲突、声明链缺失或无保留蛋白链。

**G10 先验。** `enumerate_admitted_assembly(directory, admission, *, pair_id, receptor_id, protocol, declared_chains=None)` 先要求 `admission` 是 `G10Admission` 实例，再调用 `require_included(pair_id, receptor_id)`；未纳入、被拒绝或未知组合均抛出 `InputError`。随后只取该纳入条目的 `pdb_id`、`target_uniprot` 与 `assembly_id`，转交 `enumerate_assembly`。准入对象本身不携带获取目录路径，调用方负责传入与该条目 `pdb_id`/UniProt accession 对应的冻结获取目录。

**合成夹具与边界。** `tests/unit/dock_assembly_support.py` 提供 `Entity`、`Chain`、`AssemblySpec`、默认 `BASE`、`mmcif_text` 与 `frozen_directory`。它生成的最小完整 mmCIF 含 `_entry`、`_entity`、`_struct_asym`、聚合物实体的 `_entity_poly` 与 `_pdbx_poly_seq_scheme`、`_pdbx_struct_assembly`、`_pdbx_struct_assembly_gen`、`_pdbx_struct_oper_list` 与 `_atom_site`，再通过真实 `rnp.acquire.freeze.acquire`、`FakeFetcher` 与 `FakeClock` 生成 `complete` 冻结目录。默认 `BASE` 含实体 1（`polypeptide(L)`，实例 `A`、`B`）与实体 2（`non-polymer`，实例 `L`，`comp_id=LIG`）。本切片只做内存枚举：不写磁盘，不展开对称拷贝，不按口袋裁链，不生成组分取舍、缺重原子、altloc 或离线模板决定（M3.4.3/M3.4.4），不生成 PDBQT，不接入 `check_links`，没有新 CLI、新依赖或 Vina，G11 未冻结，也未做真实体系准备。

### 3.15 M3.4.3 逐实例组分决定与重放

**当前复核结果（2026-12-30）。** 五个组分专项文件共 **383 项**（初验 346 项，历次加固分别净增 8、9、20 项），其中 `test_components_extra_guards.py` 共 49 项。Windows 定向 13 个相关文件共 **765 通过、0 跳过**；两端 Ruff 均通过。各轮全量结果见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。M3.4.4 后续已获授权并在开发树实现（合成范围，见 §3.16）。

**候选映射与异常输入。** 重放在独立计算期望记录后，将候选中的只读映射（含列表内的映射）复制为普通字典。复制保留键和数值类型，随后执行原有的数值、Schema、语义及逐叶核对，不改写候选。循环引用或递归超限会触发 `InputError`。受体标识、原位对照标识和分类表的键值即使含有无法直接打印的超大整数，也会给出对应字段的输入错误。

**2026-12-30 加固。** 组装体枚举和组分提取必须使用同一份冻结输入。第二次打开目录时，库将采集记录 SHA-256、结构相对路径和结构 SHA-256 与枚举结果逐项核对，再对实际读取的结构字节计算哈希。即使两份快照各自有效，只要上述信息有变化，就抛出 `InputError`，不生成混合来源的决定。仅采集记录的换行变化也会触发此检查。

共享的 `decode_object` 拒绝键或字符串值中的孤立 Unicode 代理码，接受合法代理对。解析或转换嵌套数值时出现递归超限，统一抛出 `InputError`。规则加载层将这些错误归为 `component_rule_invalid`，受影响类别的所有已观察实例均保留阻断行。重放使用安全的诊断格式化函数，候选对象的 `status` 或 `problems` 含超大整数时仍抛出 `InputError`。

**2026-12-30 全入口不可打印值加固（第二轮复核补漏）。** 上一轮只覆盖了 `receptor_id`、`control_comp_id` 和 `component_classes`，复核发现同类输入仍可让其余入口泄漏裸 `ValueError`（退出码 1，被当作内部错误而非显式输入拒绝）：`pdb_id` / `accession` 为超 4300 位整数时 `assembly.py` 与 `frozen.py` 的 `!r` 格式化报错，`declared_chains` 字段值或混合类型键排序/`repr` 报错，`protocol` 中期望字符串或枚举的位置含超大整数时 jsonschema 构造错误消息调用 `repr` 报错，以及 `load_config` 的 YAML 构造器对超 4300 位整数抛裸 `ValueError` 未被捕获。本轮统一收口：新增 `rnp.errors.describe`（`repr` 触发 `ValueError`/`RecursionError`/`TypeError` 时返回 `<类型 outside printable range>` 占位）；`oversized_numbers` 移入 `rnp.strict_json` 并由 `rnp.docking._numbers` 原路径再导出（行为不变），`number_problems` 的非字符串键路径改用安全渲染；`validate_protocol` 在任何字符串格式化之前执行 `number_problems + oversized_numbers` 检查并捕获递归超限，`_schema_problems` 安全格式化路径与消息；`config.validate_document` 捕获 jsonschema 错误构造阶段的 `TypeError`/`ValueError`/`RecursionError`/`OverflowError` 并回退为带字段路径的 `ConfigError`；`load_config` 将 YAML 构造阶段的 `ValueError` 包装为 `ConfigError`。`assembly.py`（`pdb_id`、`declared_chains`）、`frozen.py`（`Acquisition.item`）和 `components._clip` 同步使用 `describe`，正常字符串的既有错误消息文本保持不变。新增 36 项参数化/单元回归用例覆盖上述全部入口的正反路径。

2026-12-29，开发树已实现，未发布。A–G 授权边界与七切片顺序见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。本切片对水、金属、辅因子、原位对照和其他配体逐实例记录取舍、依据与绑定的规则引用，原位对照记为 `separated` 单独保留，关键辅因子无法由离线规则表达时阻断；不准备受体、不生成 PDB/PDBQT、不落盘、不接入 `check_links`（整合属 M3.4.7）。实现位于 `rnp.docking.components`（语义守卫位于 `rnp.docking._component_decisions`），不导入 RDKit 或 Meeko，仅从 `rnp.docking` 与 `rnp.docking.components` 导出 `COMPONENT_CATEGORIES`、`NON_NATIVE_CATEGORIES`、`COMPONENT_REASON_CODES`、`COMPONENT_WANTED`、`ComponentDecisions`、`component_decision_problems`、`decide_components`、`decide_admitted_components` 和 `replay_component_decisions`（模块另导出 `SCHEMA_NAME` 与 `RULE_SCHEMA_NAME`）。

**两份独立 Schema（Schema 先行）。** 新增 `dock_component_rule` 与 `dock_component_decisions` 两个 `1.0` 闭合 Schema（全部字段必填、`additionalProperties: false`），其中决定记录自 M3.4.7 起加入 `LINK_RECORD_SCHEMAS`，规则原件单独传入。共享 `$defs`（`sha256`、`acquisition_file_ref`、`version_label`、`rule_reference`、`nullable_rule_reference`、`blocked_component` 等）直接复制自 `dock_receptor_preparation` 与 `docking_protocol`，不手工重打。

- `dock_component_rule`：`explicit_per_component` 类别离线规则原件（`rule_bytes` 原始 bytes 的严格 JSON 内容）的格式，含 `rule_id`、`rule_version`、`category`（`water`/`metal`/`cofactor`/`other_ligand`，不含 `native_control`）以及 `comp_id_rules`（`comp_id` 级默认规则）与 `instance_rules`（精确实例覆盖规则）。非辅因子条目为闭合的 `{comp_id, decision, reason[, 定位字段]}`，`decision ∈ {kept, removed, blocked}`，`reason` 非空白且无首尾空白；辅因子条目还必须含 `critical`（布尔）与 `template`（非空白字符串或 `null`）。`instance_rule` 定位字段为 `label_asym_id`、`auth_asym_id`（均 `^[A-Za-z0-9]+$`）、`auth_seq_num`（整数）与 `ins_code`（`^[A-Za-z]?$`）。条目重复键与跨字段语义由运行时检查。
- `dock_component_decisions`：M3.4.3 输出记录，12 个顶层字段：`schema_version`、`receptor_id`、`pdb_id`、`assembly_id`、`protocol_id`、`status`（`decided`/`blocked`）、`source`、`native_control_target`（`comp_id` + `label_asym_id`）、`retained_protein_chains`、`component_classes`、`component_decisions` 与 `reason_codes`。`source` 与 `retained_protein_chains` 的行形状与 `dock_receptor_preparation` 完全一致，便于 M3.4.5–M3.4.7 后续衔接；`status="decided"` 只表示组分决定已解析且未阻断，**不是** `dock_receptor_preparation.prepared`，也不代表已生成受体输出。每个类别行都含 `comp_id`、`label_asym_id`、`auth_asym_id`、`auth_seq_num`、`ins_code`、`decision`、`reason`、`policy` 与 `rule` 九个字段：`explicit_per_component` 行 Schema 强制 `rule` 为非空 `rule_reference`，自描述 `remove_all`/`retain_all` 行强制 `rule` 为 `null`；原位对照行 `policy` 恒为 `extract_separately`、`rule` 恒为 `null`、`decision ∈ {separated, blocked}`（绝不出现 `kept`/`removed`）。`status` 与 `reason_codes`、阻断行、`model_count`、`requires_symmetry_expansion`、空保留链之间的条件与 `dock_receptor_preparation` 对齐（开发自测中曾发现 `decided` 分支 `then` 漏写 `properties` 包装导致空 `reason_codes` 约束失效，已在交付前修复并以 Schema 反例固化）。

**入口、冻结复核与实例定位。** `decide_components(directory, *, pdb_id, accession, assembly_id, receptor_id, protocol, rule_bytes, component_classes, control_comp_id, control_label_asym_id, declared_chains=None)` 先运行 `validate_protocol(protocol)` 取得内容派生的 `protocol_id` 并校验入口参数（`receptor_id` 匹配 `^REC-[0-9a-f]{12}$`、`control_comp_id`/`control_label_asym_id` 匹配 `^[A-Za-z0-9]+$`、`rule_bytes` 与 `component_classes` 必须是映射且类别值只能是四个非原位类别，不能填 `native_control`），随后调用 `enumerate_assembly` 完成 `open_acquisition` 目录全量哈希复核、结构文件哈希复核、组装体/对称展开/模型数/链策略/`declared_chains` 核对。组装体阻断时提前返回 `status="blocked"` 记录：五类 `component_decisions` 数组清空，`reason_codes` 含 `assembly_blocked` 及 Schema 依 `source`/`retained_protein_chains` 强制的 `multiple_models`/`symmetry_expansion_required`/`no_retained_protein_chain`，`problems` 携带带前缀的组装体诊断。

组装体 `enumerated` 时，库用 `COMPONENT_WANTED`（`ASSEMBLY_WANTED` 基础上为 `_atom_site` 增加 `auth_seq_id` 与 `pdbx_PDB_ins_code`，传入读取器前统一小写）重新读取并复核结构原始字节 SHA-256、UTF-8、`data_` 块名（忽略大小写）与 `_entry.id`。只对组装体显式列出且非蛋白的 `label_asym_id`（`assembly.other_instances` 中的实例）提取组分实例；未列入组装体的链不在组装体内，也不进入对接受体决定。组分实例定位沿用 `_receptor_decisions` 的四元组 `(label_asym_id, auth_asym_id, auth_seq_num, ins_code)`，每个实例恰好一行：同一残基的多个原子行合并为一个实例；行 `auth_asym_id` 与 `label_comp_id` 必须显式且匹配 `^[A-Za-z0-9]+$`（`comp_id` 同时满足输出 Schema 的 `comp_id` 模式）；`auth_seq_id` 须匹配 `^-?[0-9]{1,9}$` 后转 `int`（不依赖裸 `int()` 抛错，超出或非法一律 `InputError`）；`pdbx_PDB_ins_code` 缺失或为 `?`/`.`/空串记为 `""`，否则须为单个 ASCII 字母；同一四元组定位键出现多个不同 `comp_id` 直接抛 `InputError` 指明定位与冲突值。上述 `_atom_site` 行级解析失败的 `InputError` 消息均带冻结结构相对文件路径与 `atom_site[i]` 行索引（文件 + 行 + 原因，且不嵌入机器相关临时绝对路径）。所有实例按四元组字典序排序输出。

**分类不预填化学清单。** 库不硬编码水、金属或辅因子的 `comp_id` 名单，也不从口袋距离猜测取舍。实例归入五类的唯一依据是：

1. `comp_id == control_comp_id` 且 `label_asym_id == control_label_asym_id` 的实例（两个字段同时相等）归 `native_control`；`auth_asym_id` 只作为行身份字段保留和核对（例如标签链 `L` 的作者链为 `C` 时不会混用）。匹配到零个实例记 `native_control_absent` 并阻断；同一 `(comp_id, label_asym_id)` 绝不出现在非原位类别行中。
2. 其余非原生实例按调用方传入的 `component_classes`（`comp_id -> 类别`）归类，记录排序写入 `record["component_classes"]`。字典中不得出现 `native_control` 类别；非原生实例的 `comp_id` 在 `component_classes` 中无映射时直接抛 `InputError` 并列出缺失的 `comp_id` 与其所在 `label_asym_id`，绝不静默默认归入 `other_ligand`。
3. 因此同一 `comp_id` 的不同实例既可作不同取舍，也可分属不同处理对象：例如标签 `L` 上作为原位对照的 `LIG` 单独保留，而标签 `L2` 上另一个 `LIG` 实例作为 `other_ligand` 由规则决定去留。

**协议策略与离线规则解释。** `preparation.receptor` 下四类策略的行为为：

- `remove_all` / `retain_all`（自描述策略，协议 `component_rules` 对应项为 `null`）：该类每个实例分别记 `removed`/`kept`，`policy` 记录策略名，`rule` 为 `null`，`reason` 为固定协议依据文本（`{category}_policy=<policy> (self-describing protocol policy)`）。不读取该类 `rule_bytes`；`rule_bytes` 中额外无关键允许存在并被忽略。这是锁定协议显式声明的整类策略，每行保留策略依据；规则缺失、未覆盖或哈希不符时绝不用自描述策略冒充 `explicit_per_component` 的依据。
- `explicit_per_component`：该类每行 `rule` 恒写协议 `component_rules[K]` 中的绑定引用三元组（即便该行阻断也不改写为实际漂移字节的哈希），并按固定顺序核对 `rule_bytes[(rule_id, rule_version)]`：键缺失、值为 `None` 或空白 bytes 记 `component_rule_missing`；非 `bytes` 类型记 `component_rule_invalid`；实算 SHA-256 与 `content_sha256` 不符记 `component_rule_hash_mismatch`；经 `rnp.strict_json.decode_object` 严格解码失败（重复 JSON 键、`NaN`/`Infinity`、非 UTF-8、非对象根、有损小数）记 `component_rule_invalid`；经 `validate_document` 校验 `dock_component_rule` 失败记 `component_rule_invalid`；文档内 `rule_id`、`rule_version` 或 `category` 与绑定槽位不符记 `component_rule_invalid`；`comp_id_rules` 出现重复 `comp_id` 或 `instance_rules` 出现重复定位四元组（即使两行文字完全相同）记 `component_rule_duplicate`。每类只取上述顺序遇到的首个规则加载失败码：该类全部已观察实例仍各保留一行且 `decision="blocked"`、依据文本写 `"{category} offline rule unusable ({code})"`，绝不静默保留或删除任何实例。
- 规则加载成功后的实例匹配：先查 `instance_rules` 中定位四元组相等且条目 `comp_id` 与实例 `comp_id` 一致的条目（若定位相同但 `comp_id` 不同则视为不匹配并回退），再回退到 `comp_id_rules[comp_id]`；`instance_rules` 因此支持同一 `comp_id` 不同实例不同决定，实例规则覆盖 `comp_id` 默认规则而不算冲突。两者都未命中时该行 `decision="blocked"`、`reason` 为 `no offline rule entry covers this instance` 并记 `component_rule_coverage_missing`，而已被规则覆盖的其他实例仍保留各自的规则决定（同一次结果内既有规则原决定也有被阻断实例，记录整体为 `blocked`）。命中条目的 `decision` 与 `reason` 原样采用；条目本身 `decision="blocked"` 时该行阻断。
- **关键辅因子离线表达门禁。** `cofactor` 规则条目中 `critical: true` 且 `template` 为 `null` 的匹配项，其实例决定被覆盖为 `blocked`，依据记 `critical cofactor is not expressible by an offline template`，并记 `critical_cofactor_unexpressed`（加上阻断行对应的 `component_decision_blocked`），使记录必为 `blocked`、不可能进入未阻断状态。`critical: true` 且给出非空 `template` 时按条目 `decision` 执行；`critical: false` 的辅因子即使在 M3.4.3 允许 `template: null` 被 `kept`（其实际离线模板存在性、原子级映射与适用性核验属于 M3.4.4，本切片只核对关键辅因子规则声明中的离线模板表达条件）。
- **原位对照单独保留。** `native_control` 行 `decision="separated"`、`policy="extract_separately"`、`rule=null`，完整保留 `comp_id`、`label_asym_id`、`auth_asym_id`、`auth_seq_num`、`ins_code` 定位，既从对接受体保留组分集合中移出，又为 M3.1 既有跨表规则（配体 `ligand_source` 与受体 `native_control` 行的匹配、盒位点/对照关联）和后续 M3.4.7 整合单独保留该实例的位置与身份；本切片不在字节层面裁剪 PDB/PDBQT（输出属 M3.4.5）。

**状态、理由码与语义守卫。** 非提前返回路径汇总 `problem_codes`：任何类别的任一行 `decision="blocked"` 时加入 `component_decision_blocked`（Schema 双向约束保证有阻断行必有此码、无阻断行不得有此码），再加上前述规则加载/覆盖/关键辅因子/原位对照缺失码及 Schema 强制的 `multiple_models`/`symmetry_expansion_required`/`no_retained_protein_chain`（早返组装体阻断路径同样补齐这三项在数组/源事实下强制的码）。`reason_codes` 为封闭 12 码集合的排序去重结果（完整集合见 `COMPONENT_REASON_CODES`），`problems` 为带 `components[{receptor_id}/{assembly_id}]: ` 前缀的排序去重非空文本；`status` 当且仅当 `reason_codes` 为空且 `problems == ()` 时为 `"decided"`。返回前统一执行 `validate_document(record, "dock_component_decisions", ...)`（捕获 `ConfigError` 包装为 `InputError`）与 `component_decision_problems(record)` 自检（非空也抛 `InputError`）。

`rnp.docking._component_decisions.component_decision_problems(record)` 对通过 Schema 的记录返回确定性排序的语义问题列表，检查：`reason_codes` 字典序；`component_classes` 按 `comp_id` 排序且无重复 `comp_id`（Schema `uniqueItems` 放行“同 `comp_id` 不同类别”的两条对象，由语义守卫抓出）；每类行按定位四元组严格递增；四元组定位在全部五类合并后至多出现一次（跨类重复、同实例不同 `comp_id` 均拒绝）；任何组分行的 `label_asym_id` 与 `native_control_target.label_asym_id` 不与 `retained_protein_chains` 冲突；每个 `native_control` 行的 `(comp_id, label_asym_id)` 等于 `native_control_target`；非原生行绝不携带目标 `(comp_id, label_asym_id)`；自描述 `remove_all`/`retain_all` 的 `decision` 与策略相容。

**完整重放与 G10 准入入口。** `replay_component_decisions(directory, *, pdb_id, accession, assembly_id, receptor_id, protocol, rule_bytes, component_classes, control_comp_id, control_label_asym_id, declared_chains=None, candidate)` 不读取候选内容参与计算，先用相同参数从冻结原件、协议与规则字节重新调用 `decide_components` 得到新 `expected`：`candidate` 可为 `ComponentDecisions` 或其 `record` 映射（其他类型抛 `InputError`）；为 `ComponentDecisions` 时先核对 `.record` 为映射、`.status` 与 `.problems` 和 `expected` 一致（内部对空/缺 `status` 的 `.record` 做了防 `KeyError` 保护），随后对候选映射先跑 `number_problems` 与 `oversized_numbers`（拒绝 `NaN`、`Infinity`、超浮点范围整数与非字符串键）与 `validate_document`（`ConfigError` 包装为 `InputError`），再运行 `component_decision_problems` 与规范 JSON 逐叶比较（排序键、无空白、`allow_nan=False`，`True`/`1` 与 `1`/`1.0` 不等价），差异列表最多 50 条外加一条精确剩余计数行。任何语义问题或字段差异合并去重后抛 `InputError`（不修改候选对象），全部一致时返回新计算的 `expected`（即使 `expected` 为 `blocked`，原样的 `blocked` 候选也可正常重放返回；不能把候选自称 `blocked` 加几个未发生阻断码的伪阻断当合法重放）。因此即使某些篡改（如修改 `explicit_per_component` 行的 `decision` 或 `reason`、伪造与行内容无关的阻断状态/理由码）单独通过 Schema 甚至通过语义守卫，仍全部被完整重放拒绝。

`decide_admitted_components(directory, admission, *, pair_id, receptor_id, protocol, rule_bytes, component_classes, declared_chains=None)` 要求 `admission` 是 `G10Admission` 实例（否则 `InputError`），调用 `admission.require_included(pair_id, receptor_id)`（非准入项的 `InputError` 直接传播），再取该准入条目的 `pdb_id`、`target_uniprot`、`assembly_id`、`receptor_id`、`control_comp_id` 和 `control_label_asym_id` 转交 `decide_components`。

**初验记录（2026-12-29，加固前）。** 夹具 `tests/unit/dock_components_support.py` 经真实 `rnp.acquire` 与 `FakeFetcher`/`FakeClock` 生成 `complete` 冻结目录（`FakeClock` 固定时间戳，无网络、无真实 PDB）：默认含蛋白链 A/B、标签 W 上的 3 个 `HOH` 水实例、标签 M 上的 2 个 `ZN` 实例（`auth_seq_num` 201/202）、辅因子 `COF`（C1、C2）与 `FAD`（C3）、标签 `L`（`auth_asym_id="C"`、3 个原子行共享一个定位）上的原位对照 `LIG`，以及标签 `L2` 上作为其他配体的另一个 `LIG`。测试共 **346 项**（`test_component_rule_schema.py` 93 项、`test_component_decisions_schema.py` 99 项、`test_components.py` 73 项、`test_components_replay.py` 69 项，以及主 Agent 复核补写的 `test_components_extra_guards.py` 12 项），覆盖全部枚举与策略分支、多实例/多原子/插入码定位、规则七种加载失败与覆盖遗漏、关键辅因子矩阵、原位对照移出与单独保留、跨类重复/遗漏/冲突、全量防篡改重放拒绝、磁盘零写入与干净子进程不导入 Meeko/RDKit 检查；五文件在 Windows 与 WSL 均全部实跑、0 跳过。主 Agent 另用仓库外独立参照脚本（直接以 `hashlib` 与 `read_mmcf` 读冻结原件重算实例全集、期望决策与理由码，不调用被测决策库函数）对 20 个正反场景逐字段比对通过，38 项防篡改候选全部被 `replay_component_decisions` 以 `InputError` 拒绝（0 项被接受、0 个非 `InputError` 异常逃逸），重放往返 40 次全部通过；Windows 两个独立进程、WSL 两个独立进程各自输出逐字节一致，跨平台除 `source.acquisition_record_sha256` 外全部记录内容摘要一致（该文件由 `rnp.acquire` 按操作系统换行符写出，Windows 为 CRLF、Linux 为 LF；将 Windows 字节 `\r\n` 归一为 `\n` 后其 SHA-256 与 Linux 文件 SHA-256 完全相等，而库如实绑定的是文件原始字节哈希）。全量回归计数与跳过明细见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。

**边界。** 本切片只决定显式组装体中已枚举非蛋白实例的取舍与重放，不检查缺重原子、altloc、质子化或非标准残基模板（M3.4.4），不证明离线模板文件存在或化学内容正确（只核对关键辅因子规则条目的非空模板声明及规则哈希绑定），不生成受体 PDB/PDBQT 或做受体映射互证（M3.4.5/M3.4.6），不把记录接入 `check_links`（M3.4.7），也不检查 `rule_bytes` 中其他受体规则（如 `protonation_rule`）的哈希（属 `validate_receptor_contract`/M3.4.4–M3.4.7 各自职责）。`decided` 不是准备成功或 `prepared`，不证明配体口袋相容或任何结合/活性/验证结论。`component_classes` 对非原生 `comp_id` 的类别指定与 G10 原生对照目标在合成开发中由测试显式提供，程序未填写任何真实 G11 分类或取舍默认值。未新增 CLI、依赖或可选 extra，未引入 Vina，未冻结 G11，未做真实体系准备。本节验收时为开发树未提交状态；随后已随 PR #1（提交 `3989763`）合并进 `main`（合并提交 `c657c06`，`main` CI run `52746653011` 四个任务含 `R enrichment bridge` 全部通过）。

### 3.16 M3.4.4 缺重原子、altloc 与离线模板

2026-12-30，开发树已实现，未发布（验收记录见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)）。本切片只按残基核对缺重原子、显式替代构象和离线模板表达，并支持完整重放；不生成受体 PDB/PDBQT、不调用 Meeko 或 RDKit、不写磁盘、不联网、不接 `check_links`（整合属 M3.4.7）。实现位于 `rnp.docking.residues`（语义守卫在 `rnp.docking._residue_decisions`），从 `rnp.docking.residues` 与包根导出 `RESIDUE_REASON_CODES`、`RESIDUE_WANTED`、`ResidueDecisions`、`residue_decision_problems`、`decide_residues`、`decide_admitted_residues` 和 `replay_residue_decisions`。 当前初验复核：六个 M3.4.4 测试文件 **564 项**在 Windows 与 WSL 全过（加两份新 Schema 元数据共净增 566 项测试）；WSL 锁定 `dev+dock` 全量 **8,266 通过、8 跳过、0 失败**，CI 等价 `dev+chem` 在 Python 3.10/3.11/3.12 各 **7,662 通过、62 跳过、0 失败**，Windows 3.12.5 全量 **7,678 通过、35 跳过、11 失败**（11 项全部为已知原生 R 4.6.2 `0xC0000005` 限制），三套环境 `ruff check . --no-cache` 均通过。M3.4.4 随后以提交 `4d6d9b2` 经 PR #2 合入 `main`（合并提交 `d3fedae`，`main` CI run `52760271859` 四任务含 `R enrichment bridge` 全部通过）；2026-12-31 复核后的 M3.4.4.1 加固见本节下文，最新专项/全量计数以 §7.3 为准。`status="decided"` 只表示残基层决定解析完成且无阻断，**不是** `dock_receptor_preparation.prepared`。

**两份独立 Schema（Schema 先行）。** 新增 `dock_residue_rule` 与 `dock_residue_decisions` 两个 `1.0` 闭合 Schema（Draft 2020-12，全部字段必填、`additionalProperties: false`，`$id` 唯一并通过 `Draft202012Validator.check_schema`），本切片实现时均未加入 `RECORD_SCHEMAS` 或 `LINK_RECORD_SCHEMAS`。`dock_residue_decisions` 的 `source` 与 `component_decisions` 沿用 `dock_component_decisions` 形状，`retained_protein_chains` 与四个残基数组（`alternate_conformer_decisions`、`missing_atom_residues`、`nonstandard_residue_decisions`、`protonation_assignments`）的字段与 `dock_receptor_preparation` 逐字复制（共享 `$defs` 程序复制不手工重打），方便 M3.4.7 直接整合。`cofactor_templates` 记录 kept 辅因子实例的离线模板核对结果（含 M3.4.3 四元组定位、`decision`（`templated`/`blocked`）、`template` 与绑定的 `rule` 引用）。

**协议策略支持边界（不支持的在 I/O 前显式拒绝）。** `decide_residues` 先 `validate_protocol(protocol)`，随后检查受体策略：`missing_atom_policy` 只接受 `block`（Q7 禁止删除或补造重原子；`explicit_deletion_only` 抛 `InputError`），`alternate_location_policy` 只接受 `explicit_per_residue`（`highest_occupancy`、`first_altloc` 抛 `InputError`，不偷偷替研究者选构象），`protonation_policy` 支持 `explicit_per_residue` 与 `locked_template_map`（协议 `protonation_rule` 恒非空），`modified_residue_policy` 支持 `block` 与 `explicit_template_only`。不支持策略的错误消息形如 `preparation.receptor.<field>: policy <值> is not implemented in this version` 并给出 `InputError`。

**离线规则包格式与哈希绑定。** 每个非空 `*_rule` 引用指向一份 `dock_residue_rule` 严格 JSON 规则包（UTF-8、`decode_object` 拒重复键/非有限数/孤立代理码/递归超限），按顺序核对：键缺失/`None`/空白 bytes 记 `residue_rule_missing`；非 `bytes` 记 `residue_rule_invalid`；SHA-256 不等于协议 `content_sha256` 记 `residue_rule_hash_mismatch`；严格 JSON 解码失败、超浮点范围整数（`oversized_numbers`）或 `dock_residue_rule` Schema 校验失败记 `residue_rule_invalid`；文档内 `rule_id`、`rule_version`、`domain` 与槽位不符记 `residue_rule_invalid`；`comp_id_rules` 重复 `comp_id`、`instance_rules` 重复 `(label_asym_id, entity_seq_id)` 或 `templates` 重复 `template_id` 记 `residue_rule_duplicate`。规则包 `domain` 取值 `alternate_location`、`protonation` 或 `modified_residue`：`alternate_location` 包的 `templates` 与 `comp_id_rules` 必须为空，`instance_rules` 行给 `label_asym_id, entity_seq_id, comp_id, selected_altloc`；`protonation` 与 `modified_residue` 包支持 `comp_id_rules`（`comp_id -> template` 默认）与 `instance_rules`（精确残基定位覆盖，`comp_id` 必须等于该定位实际 `comp_id` 否则视为未命中），并内嵌 `templates` 模板目录（每项 `template_id, comp_id, heavy_atoms`，`heavy_atoms` 为拒绝氢拼写的非空原子名集合）。只要槽位 ref 非 `null` 就加载核对（即使当前结构中该域没有实例，绑定规则本身损坏仍会阻断）；模板引用在目录里缺失或模板 `comp_id` 不符在逐实例阶段判不可用，不影响同规则包其他已覆盖实例各自保留结果。`rule_references` 在输出记录里始终深拷贝协议三个槽位的绑定引用（含规则字节哈希不符的阻断情形），证明用的是哪一份协议绑定而非伪造哈希。

**上游完整重放与二次读取快照绑定。** `decide_residues` 接收调用方的 `component_candidate`（M3.4.3 记录或对象），先调 `replay_component_decisions` 从冻结目录、协议与规则字节完整重算上游组分决定，不信任候选内嵌值；候选不符直接抛 `InputError`（例如改了协议规则哈希导致 `protocol_id` 变化后仍传旧协议候选也会被拒绝）。上游 `status="blocked"` 时返回 Schema 合法的 `blocked` 记录：`source`、`retained_protein_chains` 与 `component_decisions` 深拷贝上游值，四个残基数组与 `cofactor_templates` 清空，`reason_codes` 写 `component_decision_blocked` 并按 `source`/`retained` 条件精确补 `multiple_models`/`symmetry_expansion_required`/`no_retained_protein_chain`（满足输出 Schema 的三组双向条件约束），详细上游原因放入 `problems`。上游 `decided` 后再次打开获取目录，核对采集记录 SHA-256 与 `structure` 文件引用未变、实际读取字节哈希与记录一致，再解析并核对块名和 `_entry.id`；两次读取之间改结构或改清单都会抛带路径 `InputError`，不生成混合来源记录。

**原子解析与元素过滤。** 使用独立 `RESIDUE_WANTED`（`ASSEMBLY_WANTED` 补 `label_atom_id`、`type_symbol`、`label_alt_id`、`label_seq_id`、`auth_seq_id`、`pdbx_PDB_ins_code`，不改 `ASSEMBLY_WANTED` 本身）。对 `retained_protein_chains` 的 `label_asym_id` 行严格校验：`label_atom_id` 匹配 `^[A-Za-z0-9][A-Za-z0-9_+'*-]{0,3}$`；`type_symbol` 匹配 `^[A-Za-z]{1,2}$`，重原子按元素判定为 `type_symbol.upper()` 不属于 `{"H", "D"}`（半胱氨酸上的 `HG` 硫氢原子元素为 H，绝不当作金属或重原子缺失）；`label_alt_id` 为 `?`/`.`/空记 `""`，否则须单字符 `[A-Za-z0-9]`；`label_seq_id` 须为 >=1 的整数（即 `entity_seq_id`）；`auth_seq_id`、`ins_code` 规则与 M3.4.3 相同；`label_comp_id` 匹配 `^[A-Z0-9]{2,8}$`（残基行 `residue` 模式）。定位按 `(label_asym_id, entity_seq_id)` 聚合：同定位的 `comp_id`、`auth_seq_num`、`ins_code` 不一致，或同一残基出现完全相同的 `(atom_name, alt_id)` 两行原子记录，均抛带源文件相对路径与 `atom_site[i]` 索引的 `InputError`（不静默合并）。非保留链 `atom_site` 行（水、金属、辅因子、原位对照/其他配体等非蛋白行及其他未保留实例行）同样对 `label_asym_id`（字符串）、`auth_asym_id`（字符串）、`auth_seq_id`、ins_code、`label_alt_id`、`label_atom_id` 与 `type_symbol` 执行上述同一正则/清洗校验，非法即抛带 `source_file: atom_site[i].<字段>` 的 `InputError`（不强求非聚合物行有整数 `label_seq_id`，不静默跳过畸形原子行；M3.4.4.1 起）；其中 `nonprotein_info` 仅用于后续 kept cofactor 的原子覆盖与 altloc 核对。

**链末端与标准重原子完整性。** 链末端按每个保留链实例实际观测到的最小与最大 `entity_seq_id` 残基定位（不补造未观测链末端残基）。标准 20 种氨基酸（侧链表直接复用 `rnp.receptors.quality._SIDE`）的基础必需重原子为主链 `N, CA, C, O` 加该残基侧链重原子集合，`OXT` 不属于基础必需集（末端 `OXT` 期待由末端离线模板 `heavy_atoms` 声明表达）。任何必需重原子不在选中重原子集合里即进入 `missing_set`；模板的 `heavy_atoms` 中要求但结构缺失的原子也并入同一 `missing_set`，最终每个 `(label_asym_id, entity_seq_id)` 至多输出一行 `missing_atom_residues`（`missing_atoms` 排序去重，`decision` 恒为 `"blocked"`），并记 `missing_atom_residue_blocked`。绝不删除残基，绝不补造重原子。

**Altloc 逐残基显式决定。** `altloc_ids` 取残基全部原子行（含氢行）非空 `label_alt_id` 的排序去重列表：

- 无 altloc（空列表）：不出 `alternate_conformer_decisions` 行，选中重原子为全部重原子名集合。
- 退化单个非空 altloc（只有 1 个种类，无法满足 Schema `altloc_ids` `minItems: 2`）：不出 altloc 行，加 `unresolved_alternate_conformer` 阻断，跳过该残基的缺重原子/protonation/nonstandard 出表；若它属于必需 protonation 目标再补 `protonation_template_unavailable`。
- 至少两种 altloc：查 `alternate_location` 规则包 `instance_rules` 中定位与 `comp_id` 同时匹配的条目。命中且 `selected_altloc` 属于 `altloc_ids` 时写 `selection="selected"`，选中重原子取 `alt_id` 为 `""` 或选中构象的重原子名集合；未命中、规则加载失败或选中值越界（`selected_altloc` 不在观测 `altloc_ids` 中）写 `selection="unresolved"`、`selected_altloc=None` 和对应非空 `basis` 说明，加 `unresolved_alternate_conformer`，跳过该残基后续三类出表（必需 protonation 目标同样补 `protonation_template_unavailable`）。重原子去重按原子名取集合，不需要坐标（坐标一致性属 M3.4.6）。

**离线质子化模板。** `protonation_rule` 包的 `templates` 表同时充当受体离线模板目录（供质子化模板与下方 kept cofactor 模板名查表）。必需质子化目标为组氨酸（`HIS`）、半胱氨酸（`CYS`）及链末端残基；查表命中时先要求模板在 `templates` 目录存在且目录项 `comp_id` 等于残基 `comp_id`，再核对模板 `heavy_atoms` 全部在选中重原子中：齐全才写 `protonation_assignments` 行（`template` 为目录 `template_id`，`basis` 记录策略与模板名），模板要求的重原子缺失则并入 `missing_set`。`explicit_per_residue` 策略只读 `instance_rules`（忽略 `comp_id_rules`）；`locked_template_map` 先 `instance_rules` 再回退 `comp_id_rules` 的 `comp_id` 映射。任何必需目标最终未写出 `protonation_assignments` 行时记 `protonation_template_unavailable`（整体 `blocked`）；非必需且**无规则命中**的普通标准残基不写行、不报 `protonation_template_unavailable`；但只要规则已命中（`instance_rules` 或 `locked_template_map` 回退的 `comp_id_rules`），无论该残基是否必需，模板不在目录或 `comp_id` 不符一律记 `protonation_template_unavailable` 阻断（M3.4.4.1 起，不再静默丢弃显式规则），模板重原子缺失并入 `missing_set` 同时记 `missing_atom_residue_blocked` 与 `protonation_template_unavailable` 阻断。

**修饰/非标准残基。** 不在标准 20 氨基酸侧表键集合内的残基按修饰残基处理（基础侧链检查不套用标准氨基酸表）。`modified_residue_policy="block"` 写 `decision="blocked"`、`template=None` 并加 `nonstandard_residue_blocked`（协议槽位 `modified_residue_rule` 按协议 Schema 为 null）；`explicit_template_only` 先查 `instance_rules`（定位与 `comp_id` 匹配）再回退 `comp_id_rules` 的 `comp_id`，命中且模板在 `templates` 目录、`comp_id` 匹配且 `heavy_atoms` 全部观测到才写 `templated` 与非空 `template`；模板目录缺失、`comp_id` 不符或模板重原子缺失（缺原子同时并入 `missing_set`）均写 `blocked`、`template=None` 并加 `nonstandard_residue_blocked`。

**Kept 辅因子离线模板核对。** 只处理上游 `component_decisions.cofactor` 中 `decision="kept"` 的实例，按 `(label_asym_id, auth_asym_id, auth_seq_num, ins_code)` 完整四元组定位排序与索引（与 M3.4.3 实例定位一致，不混 `auth_asym_id` 不同的实例）。模板名取自上游 `cofactor` 类别 `dock_component_rule` 对应实例规则（`instance_rules` 优先于 `comp_id_rules`），`cofactor_policy` 为自描述 `retain_all` 时没有规则声明模板（`template_name=None`、`rule=None`）。模板可表达要求同时满足：模板名非空且存在于已验证 `protonation` 规则包的 `templates` 目录、目录项 `comp_id` 与该 cofactor `comp_id` 相同、该 cofactor **不存在未解决的非空 `label_alt_id` 构象标签**、且目录 `heavy_atoms` 全部被该实例 `alt_id=""` 的公共重原子观测覆盖。禁止把不同 altloc 构象的原子行并集起来凑齐模板原子（主 Agent 复核曾以探针复现 A 构象 `C1` 加 B 构象 `O1` 被误拼成完整模板，已修复并以回归测试锁定）。不满足时写 `decision="blocked"`、`template=None` 并加 `cofactor_template_unavailable`。`protonation` 规则包不可用时 cofactor 目录同样不可用，无法 templated。

**理由码与自检。** 封闭 14 个理由码（`RESIDUE_REASON_CODES` 为字典序元组，与 Schema `$defs.reason_code.enum` 完全一致）：`assembly_blocked`、`cofactor_template_unavailable`、`component_decision_blocked`、`missing_atom_residue_blocked`、`multiple_models`、`no_retained_protein_chain`、`nonstandard_residue_blocked`、`protonation_template_unavailable`、`residue_rule_duplicate`、`residue_rule_hash_mismatch`、`residue_rule_invalid`、`residue_rule_missing`、`symmetry_expansion_required`、`unresolved_alternate_conformer`。返回前 `_finished` 强制 `validate_document`（`ConfigError` 包为 `InputError`）和 `residue_decision_problems` 语义守卫（理由码字典序、五类列表定位严格递增唯一、跨残基表定位身份一致、保留链归属与 cofactor 链隔离、altloc 选择一致性及单向理由码包含关系；Schema 另强制 `decided`/`blocked` 与空 `reason_codes`/无阻断行及 `model_count`/对称展开/空保留链三组 iff 条件）。注意 `assembly_blocked` 保留在封闭词表内供契约完备性声明，上游组装体阻断在当前实现中经上游 `component_decisions` 阻断以 `component_decision_blocked` 表达。

**完整重放。** `replay_residue_decisions` 先调 `decide_residues` 从冻结原件、协议和规则字节完整重算 `expected`，再核候选：`ResidueDecisions` 对象另查 `.status`（防 `KeyError`）与 `.problems` 元组相等；候选嵌套只读 `MappingProxyType` 经 `_candidate_tree` 复制为普通 dict 而不改候选；随后执行 `number_problems` + `oversized_numbers`（循环/超深捕获 `RecursionError` 转 `InputError`）、Schema 校验、`residue_decision_problems` 和规范 JSON 逐叶比较（`True`/`1`、`1`/`1.0` 不等价，差异最多 50 条加剩余计数行）。任何差异或语义问题抛带字段路径 `InputError`；一致返回新计算的 `expected`（`expected` 为 `blocked` 时原样候选也可重放）。候选或入口参数中的超大整数（如 `10**5000`）和孤立代理码诊断经 `describe` 与 `safe_text` 安全渲染，可正常 UTF-8 编码输出。

**M3.4.4.1 边界加固（2026-12-31，未发布）。** 针对合并后 `main`（`d3fedae`）独立核查发现的问题做了最小修补，未改 Schema、理由码词表或策略支持范围：

- **B1 非必需显式规则不再静默丢弃。** 原实现对非必需标准残基命中了 `protonation` 规则但模板不在目录或 `comp_id` 不符时产出 `decided` 且缺该残基分配行；现改为规则命中后未写出分配行即记 `protonation_template_unavailable` 阻断，并同步阻断重放闭环。非必需且无规则命中的普通标准残基行为不变。
- **B2 非蛋白原子行畸形字段显式拒绝。** 原 `_collect_nonprotein_heavy` 对非法 `label_atom_id`/`type_symbol`/`label_alt_id` 静默 `return`（甚至漏记 `label_alt_id="AB"` 使 kept cofactor 误判 `templated`）；现对非保留链行统一抛带文件与 1 起 `atom_site[i]` 索引的 `InputError`。
- **R1–R3 入口参数与错误消息 UTF-8 安全。** `open_acquisition` 拒绝非 `str`/`os.PathLike` 的 `directory`（含 `__fspath__` 非字符串返回值）及含孤立代理码的路径，统一抛 `InputError` 而非裸 `TypeError`；`_identifier` 经 `safe_text` 转义。`enumerate_assembly` 在 I/O 前校验 `accession` 为规范 UniProt 登录号（与 `dock_assembly_enumeration` Schema 同一正则）且 `assembly_id` 为无孤立代理码的单行 UTF-8 文本（避免代理码进入输出记录后无法编码为 UTF-8 JSON）。`rnp.errors` 新增 `safe_text` 用于 `strict_json.number_problems`/`oversized_numbers` 和 `config.validate_document` 的报错路径拼接：孤立代理码键统一渲染为字面 `\uXXXX` 文本，保证候选或 `protocol` 字典带畸形键时抛出的 `InputError`/`ConfigError` 经 `as_json_error`（`ensure_ascii=False`）也能严格 UTF-8 编码。

加固后六个 M3.4.4 测试文件为 **603 项**（净增 39 项于 `test_residues_extra_guards.py`），全套测试新增 **62 项**（其中 54 项在 `d3fedae` 未修复源码上实测失败）；WSL 锁定 `dev+dock` + R 4.5.2 全量 **8,328 通过、8 跳过、0 失败**，Windows 3.12.5 `dev+chem` 独立快照全量 **7,754 通过、32 跳过、0 失败**（本轮原生 R 4.6.2 的 11 项既往间歇 `0xC0000005` 用例全部通过，另有 3 项环境相关跳过用例本轮实际运行并通过；正式 R 支持范围仍限 Linux/WSL R 4.5.2）。本节 M3.4.4.1 代码与测试随提交 `1ea60e2` 推送分支 `feat/m3441-hardening` 并发起 PR #3，PR CI run `52892270388` 三个 Python 版本 `lint + tests` 全部通过；随后经研究者确认合并入 `main`（合并提交 `12c54ba`），合并后 `main` CI run `52896560054` 四个任务（含 `R enrichment bridge` R 4.5.2）全部通过，未打标签、未发布。

**边界。** 本切片只证明合成残基在冻结结构、协议与绑定离线规则字节下的决定与重放自洽：不读取或验证真实化学拓扑/键级/电荷模型（模板内容只按声明的 `heavy_atoms` 覆盖核对），不证明离线模板在 Meeko 中可被实际写出，不生成受体 PDB/PDBQT（M3.4.5）、不做原子映射互证（M3.4.6）、不接 `check_links`（M3.4.7），也不决定 `retained` 缺原子放行（Q7 下只阻断）。模块不导入 Meeko/RDKit，未新增 CLI、依赖或可选 extra，未引入 Vina，未填写 G11 科学默认值，未做真实体系准备。

### 3.17 M3.4.5 受体 PDB/PDBQT 双输出与离线模板包

2026-12-31，在开发分支 `feat/m345-receptor-outputs`（从合并了 M3.4.4.1 的 `main` 提交 `12c54ba` 拉出）实现，未发布（验收记录见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)）。本切片从上游已 `decided` 的组分决定与残基决定生成供 M4 的**刚性受体 PDBQT**精确字节与供姿势检查的**匹配受体 PDB**精确字节，记录工具、协议、输入与两个输出的哈希并在内存中返回（`dock_receptor_preparation.status="prepared"`）；磁盘写出属 M3.6，正式映射互证属 M3.4.6，记录整合入 `check_links` 全套流程属 M3.4.7。全程合成夹具、纯内存不写盘、不联网、不引入 Vina、不冻结 G11、不做真实体系准备、不声称结合/活性/验证结论。`prepare_receptor` 返回的 `status="prepared"` 只表示本切片的离线双输出契约满足，不替代完整 G11 协议下的真实体系准备。

**Schema 先行与协议槽位（有一个协议破坏性字段变更）。**

- 新增独立闭合 `1.0` Schema `dock_receptor_template`（Draft 2020-12，`additionalProperties: false`，通过 `Draft202012Validator.check_schema` 与 `test_schema_metadata.py`），**未加入** `RECORD_SCHEMAS` 或 `LINK_RECORD_SCHEMAS`。9 个必填顶层字段：`schema_version`（`"1.0"`）、`rule_id`、`rule_version`、`meeko_version`（`const: "0.9.0"`）、`mk_prep`（闭合对象：`merge_these_atom_types` 为 `H`/`HD` 无重复子集、`charge_model ∈ {gasteiger, zero}`、`compute_charges` 强制 `const: true`）、`template_map`（`template_id -> meeko_key` 行数组）、`comp_id_templates`（`comp_id -> meeko_key` 行数组）、`residue_templates`（非空字典，键为 Meeko 模板键，值为闭合 `{smiles, atom_name, link_labels}`，同一模板内原子名唯一，模式 `^[A-Za-z0-9][A-Za-z0-9_+'*-]{0,3}$`）和 `padders`（非空字典，值为闭合 `{rxn_smarts, adjacent_res_smarts, auto_blunt}`）。
- `docking_protocol.schema.json` 的 `preparation.receptor` 新增第 19 个**必填**字段 `receptor_template_rule`（`nullable_rule_reference`：`rule_reference` 或 `null`）。它遵循协议“每个对象 `required == list(properties)`、无默认值”的既有约定：不做受体准备或测试不绑定模板的协议显式填 `null`（`synthetic_protocol()` 已默认填 `None`，所有从它派生的测试夹具自动兼容）；`protocol.py` `_RULE_REFERENCE_PATHS` 已纳入该路径，同一 `(rule_id, rule_version)` 在不同槽位绑定不同哈希仍会被 `validate_protocol` 拒绝。槽位为 `None` 时 `protocol_id` 的计算规则不变；槽位非空时 `protocol_id` 绑定其 `rule_id`、`rule_version` 与 `content_sha256`。**外部手写协议升级时需显式补上 `"receptor_template_rule": null`（或有效模板包引用）**，否则协议 Schema 校验报缺字段。测试侧 `synthetic_protocol()` 默认加 `null` 后，所有由它派生的配体测试协议 `protocol_id` 也随之改变（仅多一个 `null` 字段），使含 `protocol_id` 字段的报告/记录哈希改变；经外部隔离进程对 `main` `12c54ba` 与本树逐字段对账证明差异仅限 `protocol_id`（PDBQT/SDF 字节与 `rebuild` 记录哈希完全不变）后，同步刷新了 `dock_crosscheck_acceptance.py` 与 `dock_integration_acceptance.py` 中含该哈希的字面量及两个 `OVERALL_SHA256`（文件注释已写明原因，4 个配体验收文件合跑 132 通过）。
- 输出记录 `dock_receptor_preparation` 的 Schema **未改动**（14 个顶层字段、8 个理由码封闭词表），M3.4.5 直接产出该既有 Schema 的记录。

**模块、导出与可选依赖隔离。** 新增 `rnp.docking.receptor_outputs`（从 `rnp.docking` 根包同时导出 `RECEPTOR_PREPARATION_REASON_CODES`（8 码有序元组，与 Schema 枚举一致）、`ReceptorPreparation`、`prepare_receptor` 和 `replay_receptor_preparation`）与纯 stdlib 底层格式/解析模块 `rnp.docking._receptor_io`（`PDB_LINE_WIDTH = 79`、`PDBQT_LINE_WIDTH = 79`、`PdbAtom`、`PdbqtAtom`、`format_pdb_atom_line`、`parse_pdb_atoms`、`parse_rigid_pdbqt_atoms` 和 `dual_output_differences`；M3.4.6 P0 收紧后 `parse_pdb_atoms` 只接受 `ATOM` 行加末尾唯一 `END`，拒绝一切 `TER` 行与缺 `END` 文本，见 §3.18）。`receptor_outputs` 顶层只导入 stdlib 与 rnp 内部离线模块，`meeko`/`rdkit` 均在函数内延迟导入；`test_dock_dependencies.py` 的全模块阻断导入测试（`sys.modules` 置 `None` 阻断 Meeko/RDKit/SciPy/Gemmi/tqdm 后遍历导入所有 `rnp` 模块）与“导入根包不加载 Meeko/RDKit”测试均通过。Meeko 未安装时 `prepare_receptor` 在 I/O 前抛 `InputError`（提示安装可选 `dock` extra）；已安装 Meeko/RDKit 版本与协议 `tool_versions` 不一致时同样**在 I/O 前抛 `InputError`**（不返回 `blocked` 记录，属于环境/协议不匹配输入错误）。

**三项工程契约的落地。**

1. **离线模板资产显式映射与哈希绑定（契约 1）。** `prepare_receptor` 要求 `protocol.preparation.receptor.receptor_template_rule` 为非空 `rule_reference`（为 `None` 时在 I/O 前抛 `InputError`）。`template_bytes` 必须为非空 `bytes` 且 `sha256` 等于引用 `content_sha256`，再经 `decode_object` 严格 JSON（拒重复键、`NaN`/`Infinity`、孤立代理码、非法 UTF-8）、`oversized_numbers`、`dock_receptor_template` Schema 校验，核对文档 `rule_id`、`rule_version` 与引用一致且 `meeko_version` 等于协议 Meeko 版本；`template_map` 中重复 `template_id` 或 `comp_id_templates` 中重复 `comp_id`（即使行因 `meeko_key` 不同而通过 Schema `uniqueItems`）一律阻断；所有 `meeko_key` 必须存在于 `residue_templates`。用 `ResidueChemTemplates.from_dict` 以包内 `residue_templates`、`padders` 和 **`ambiguous={}`** 构造闭集模板对象，并对输入 PDB 中**每一个** Meeko 残基键（`f"{pdb_chain}:{auth_seq_num}{ins_code}"`）都给出 `set_template` 条目。Meeko `Polymer.__init__` 对“不在 `set_template` 且 `resname` 不在 `residue_templates`/`ambiguous`”的残基会联网拉取 PDB CCD 模板——本切片通过全量 `set_template` 使该分支在结构上不可达（测试将 `meeko.polymer.build_noncovalent_CC`、`build_linked_CCs` 与 `socket.socket` 全部替换为抛错桩后仍得到字节完全一致的 `prepared` 结果）。模板查找顺序显式固定：质子化分配行（`protonation_assignments`）的 `template`（即 `template_id`）经 `template_map` 取键；无质子化行的非必需标准氨基酸经 `comp_id_templates[comp_id]` 取键（不交给 Meeko `ambiguous` 猜 HIE/HID 等互变异构体）；非标准残基必须将 `nonstandard_residue_decisions` 中 `templated` 行的 `template` 经 `template_map` 解析，若同时有质子化分配，两条引用必须各自解析到同一 `meeko_key`，缺项或冲突均阻断，禁止回退到 `comp_id_templates`；kept 辅因子取其 `cofactor_templates` 行的 `template` 经 `template_map`；kept 其他非蛋白组分（`retain_all` 的水/金属/其他配体等）经 `comp_id_templates[comp_id]`。任一路径缺键或键不在 `residue_templates` 即阻断为 `preparation_failed`，绝不回退 CCD 或默认模板。
2. **`mk_prep` 参数显式绑定与禁止删残基/补原子（契约 2）。** 受体 PDBQT 制备参数只取自哈希绑定的模板包 `mk_prep`（`merge_these_atom_types`、`charge_model`）；`compute_charges=True` 作为显式写入包的常量参数，确保电荷由锁定版本 RDKit 对包内 SMILES 计算 Gasteiger（或 `charge_model="zero"` 时置零），不依赖 Meeko 本地未哈希绑定的 `template_charges.json`。其余 `MoleculePreparation` 参数显式固定为非柔性常量（`rigidify_bonds_smarts=[]`、`rigidify_bonds_indices=[]`、`add_index_map=False`、`remove_smiles=False`）。`Polymer.from_pdb_string` 显式传 `allow_bad_res=False`、`residues_to_delete=None`、`delete_bad_res_from_box_radius=None`、`bonds_to_delete=None`、`blunt_ends=None`、`forgive_extra_bonds=False`、`adj_padding=False`、`wanted_altloc=None`、`default_altloc=None`：任何未匹配模板、未解析残基或 altloc 未满足都会触发 `PolymerCreationError`，库将其捕获并转为 `blocked`/`preparation_failed`，绝不删残基、绝不补重原子、绝不静默忽略失败实例（测试覆盖错误映射 `HIE-T -> ALA` 使模板不匹配、额外畸形几何源原子导致匹配失败均阻断且无输出字节）。上游 `status="blocked"` 时根本不调用 Meeko，直接投影传播为合法的 `blocked` 记录。
3. **显式原子对应与双输出一致性（契约 3）。**
   - **只把已决定保留的原子送进 Meeko。** 在完成上游 `replay_component_decisions`、`replay_residue_decisions`（候选篡改直接 `InputError`）后，再次打开冻结目录核对采集记录 SHA-256 与 `structure` 引用并复算结构文件字节哈希，解析带 `Cartn_x/y/z` 的 `atom_site`（坐标 token 非有限数或畸形抛带 `atom_site[i]` 的 `InputError`）。蛋白残基取保留链实例的重原子（`type_symbol` 为 `H`/`D` 的源氢行不送入 Meeko，质子化氢全部由绑定模板统一生成）；有 `selection="selected"` altloc 行的残基只保留 `alt_id` 为 `""` 或选中 `selected_altloc` 的原子，无 altloc 行只保留 `alt_id == ""`。非蛋白原子按完整四元组 `(label_asym_id, auth_asym_id, auth_seq_num, ins_code)` 匹配上游 `decision="kept"` 的实例；`removed` 与原位对照 `separated` 的原子绝不进入输入；kept 组分若出现非空 `alt_id` 原子直接阻断为 `preparation_failed` 而非丢弃。
   - **PDB 字段可表示性与确定性链映射。** 蛋白与 kept 组分共用的每个输出 `label_asym_id` 分配唯一单字符 PDB 链 ID（优先其唯一单字符 ASCII 字母数字 `auth_asym_id` 且未占用，否则从 `A–Z, 0–9, a–z` 顺序取首个未用字符，上限 62 个链标签）；`resnum` 取源 `auth_seq_num` 且须在 `-999..9999`，`icode` 为空或单字母，`resname` 为原 `comp_id`（须为 1–3 位 ASCII 字母数字——保留原残基名如 `HIS` 而不改写为 `HIE`，输出残基名经 `monomer.input_resname` 验证），原子名匹配 4 列以内正则，坐标经 `format_pdb_atom_line` 检查有限且满足 `8.3f` 宽度并 `abs <= 999.9995`。任何两个源组映射到同一个 Meeko 残基键、或任何字段放不进 PDB 定宽列（如 5 位 `auth_seq_num=10000`、超 3 字符 `comp_id`），都在 Meeko 运行前阻断为 `preparation_failed`，绝不截断编号或串号。
   - **同源双输出字节与独立回读互证。** `receptor.pdbqt` 取 Meeko 官方 `PDBQTWriterLegacy.write_from_polymer(poly)` 的刚性输出（核验 `flex == {}`、`poly.get_ignored_monomers() == {}`、`poly.get_valid_monomers()` 键集合与输入 `res_id` 集合完全相等、所有 monomer `is_movable` 为 False）。**不使用 `poly.to_pdb()`**：实测它在 `merge_these_atom_types=['H']` 时不跳过 `is_ignore` 的合并氢（43 行对 PDBQT 的 27 行），会导致 PDB 与 PDBQT 原子集不一致。`receptor.pdb` 改为遍历与 `write_from_polymer` **完全相同的** `poly.get_valid_monomers().items()` 和 `not atom.is_ignore and not monomer.is_flexres_atom[atom_idx]` 过滤顺序，用相同的 `serial`（1 起连续）、`monomer.atom_names[r_idx]`、`monomer.input_resname`、`chain`、`resnum`、`icode`、`atom.coord` 与元素符号经 `format_pdb_atom_line` 写出（`ATOM` 记录、空白 altloc、占用率 `1.00`、温度因子 `0.00`、`\n` 换行、末尾 `END\n`，固定 79 列行宽）。生成后用 `_receptor_io.parse_pdb_atoms` 和 `parse_rigid_pdbqt_atoms` **独立回读两份字节**，要求行数一致且逐行 `dual_output_differences` 为空（`serial`、`atom_name`、`resname`、`chain`、`resnum`、`icode` 与三位小数坐标完全相同），且每行 `(chain, resnum, icode)` 都属于已准备组；任何差异、CR 或非 ASCII 都阻断为 `preparation_failed`，不返回字节。
   - **原子对应表与源重原子双射核验。** `ReceptorPreparation.atom_correspondence` 是内存中的元组（元素为 15 键普通 dict，**不写入** `dock_receptor_preparation` JSON 记录、不进 `check_links`），每个输出原子恰一行：`serial`、`atom_name`、`resname`、`chain`（输出 PDB 链 ID）、`resnum`、`icode`、`element`、`label_asym_id`、`auth_asym_id`、`auth_seq_num`、`ins_code`、`entity_seq_id`（蛋白残基为整数 `entity_seq_id`，非蛋白组分为 `None`）、`comp_id`、`source_atom_name`（源原子名或 `None`）、`role`（`"source_atom"` 或 `"template_added_hydrogen"`）。映射链为：非忽略 `molsetup` 原子的 `atom.index` 经 `monomer.molsetup_mapidx` 映射到 monomer `rdkit_mol` 索引 `r_idx`（取模板 `atom_names[r_idx]`），再经 `monomer.mapidx_to_raw.get(r_idx)` 取原始输入 PDB 该残基内的原子序号 `raw_idx`：非 `None` 时要求坐标与对应输入原子在协议 `tolerances.prepared_coordinate_angstrom` 内（欧氏距离；M3.4.6 P0 绑定，见 §3.18）且元素为非氢并记 `role="source_atom"`；为 `None` 时强制要求该原子元素原子序数为 1（氢）并记 `role="template_added_hydrogen"`（若出现无源映射的非氢原子立即阻断）。遍历结束后强制 `seen_source` 等于全部输入源重原子索引集合（`input_units` 中 `written_atoms` 的索引全集），即**每个已保留源重原子在输出中恰好出现一次、零遗漏、零重复**。正式冻结 mmCIF 到 PDB/PDBQT 的 Schema 化双向映射记录与互证报告由 M3.4.6 在此基础上建立。

**上游记录投影与 `dock_receptor_preparation` 自洽。** `dock_receptor_preparation` 的 `source`、`retained_protein_chains` 与四个残基数组逐字深拷贝自完整重放后的 M3.4.4 记录（M3.4.4 这些字段本就逐字复制自本 Schema），`component_decisions` 把上游 9 字段行投影为 Schema 要求的 7 字段行（去掉 `policy`、`rule` 两键，`native_control` 保留 `decision="separated"` 行），`protocol_id` 用 `validate_protocol(protocol)` 派生值。`reason_codes` 严格从 Schema 的 7 组双向 iff 条件（`model_count>=2` ↔ `multiple_models`、对称展开 ↔ `symmetry_expansion_required`、空保留链 ↔ `no_retained_protein_chain`、未解决 altloc 行 ↔ `unresolved_alternate_conformer`、blocked 缺原子行 ↔ `missing_atom_residue_blocked`、blocked 非标准行 ↔ `nonstandard_residue_blocked`、任一 blocked 组分行为 ↔ `component_decision_blocked`）从当前行/来源谓词派生，保证 Schema 条件 100% 满足；上游 `blocked` 携带了 8 码之外的理由码（如 `protonation_template_unavailable`、`cofactor_template_unavailable`、`residue_rule_*`）或派生集合为空时补 `preparation_failed`；上游 `decided` 阶段的任何准备失败一律 `status="blocked"` 且 `reason_codes` 含 `preparation_failed`（其余 iff 码若存在也一并保留）。`blocked` 记录 `outputs` 两个字段均为 `null` 且 `pdb`/`pdbqt` 均返回 `None`（不输出任何未经验证的半成品字节）；`prepared` 时 `outputs.receptor_pdbqt` 与 `outputs.receptor_pdb` 分别给出固定 POSIX 相对路径 `"receptor/receptor.pdbqt"`、`"receptor/receptor.pdb"` 及精确字节 `sha256`。每条返回记录（含所有 `blocked` 路径）在 `_finish` 中强制执行 `validate_document(record, "dock_receptor_preparation", ...)` 与 `receptor_decision_problems(record)`，内部自检失败抛 `RuntimeError`；测试另验证 `prepared` 与 `blocked` 记录均能通过 `check_links(protocol, {"dock_receptor_preparation": [record]})`（零配体记录也允许，见 `links.py`）。

**完整重放 `replay_receptor_preparation`。** 先从原始输入完整重算 `expected = prepare_receptor(...)`，再按候选类型核验：`candidate` 为 `ReceptorPreparation` 对象时，额外核对 `.status`、`.problems` 元组、`.pdb` 与 `.pdbqt` 精确字节相等（含 `blocked` 时两者均为 `None` 的核对，防止给 `blocked` 塞字节）以及 `atom_correspondence` 的规范 JSON 相等；`candidate` 为普通 `Mapping`（只读 `MappingProxyType` 亦可，经 `_candidate_tree` 物化）时视为纯记录映射候选，核对记录本身（PDB/PDBQT 字节不在 Schema 记录内，只有哈希在 `outputs` 中核对——此区别在 docstring 中明确写出）。随后执行 `_numeric_problems`（`number_problems` + `oversized_numbers`）、`validate_document`、`receptor_decision_problems` 与规范 JSON 逐叶比较（`True`/`1`、`1`/`1.0` 不等价，差异最多 50 条加剩余计数行），任何差异抛带字段路径的 `InputError`（循环/超深捕获 `RecursionError` 转 `InputError`，孤立代理码键经 `safe_text` 使 `InputError` 的 `as_json_error` 可严格 UTF-8 编码），完全一致返回新计算的 `expected`。

**错误分层小结。** 抛 `InputError` 的输入/边界错误：协议 Schema/跨字段非法、不支持策略、`receptor_template_rule` 为 `null`（三者均在 I/O 前）、Meeko 未安装或 Meeko/RDKit 版本与 `tool_versions` 不符（I/O 前）、上游 `component_candidate`/`residue_candidate` 重放不符、冻结快照或结构哈希漂移、结构 `Cartn` 坐标 token 非法、`directory` 非路径或含孤立代理码、`accession` 非规范 UniProt 格式、`replay` 候选不符。返回 `blocked`（`preparation_failed`）的条件：上游 `residue`/`component` 决定阻断的传播，以及上游 `decided` 之后模板包字节/哈希/JSON/Schema/标识/重复映射/映射键缺失、`ResidueChemTemplates` 构造失败、PDB 字段不可表示或组碰撞、Meeko 抛错或忽略残基或产生柔性/缺失/多余 monomer、原子映射不闭环、双输出回读不一致。不写任何文件、不修改候选输入对象。

**合成夹具与验收结果。** `tests/unit/dock_receptor_outputs_support.py` 在运行时从已安装 Meeko 的本地包数据 `residue_chem_templates.json` 读取所需标准模板（`ALA`/`TYR`/`SER`/`GLY`/`CYS`/`VAL`/`MET`/`HIE`/`HID`/`HOH`/`ZN`）与 5 个 `padders`（函数内延迟导入 Meeko，support 模块本身在无 Meeko 环境下可导入且不加载 RDKit/Meeko），外加自定义显式氢 `COFX` 模板（`smiles` 为 `C([H])([H])([H])O[H]`，`atom_name` 为 `C1`/`O1` 与氢名）映射 `COF-T`，构造闭集离线模板包并用 `sha256` 绑定进 `receptor_template_rule`；夹具协议把 `tool_versions.rdkit.version` 设为实测 RDKit 版本。为让 Meeko 距离推键与模板匹配具备真实键长几何，夹具用固定 seed `42` 嵌入各模板构象并把重原子坐标写入 `fx` 夹具 mmCIF 的 `Cartn_x/y/z`（列位置由循环表头 `tags.index` 动态解析），各残基间距 8 Å 以上避免偶然跨残基成键（Meeko 通过 `padders` 正常封端），再经 `fx.sync_structure_bytes` 更新冻结清单哈希。

**初验记录（加固前）。** 初验新增测试文件 4 个共 **326 项**（另有 `test_schema_metadata.py` 因新 Schema 自动 +1 项，全仓收集净增 **+327** 项）：`test_dock_receptor_template_schema.py` **105 项**（纯 Schema 正反例与 `receptor_template_rule` 协议槽位，不依赖 Meeko）、`test_receptor_outputs.py` **97 项**（Meeko 正例/阻断/三契约/零写盘/上游重放拒绝）、`test_receptor_outputs_replay.py` **80 项**（全字段篡改矩阵、对象候选篡改、只读映射、数值/循环守卫、`PYTHONHASHSEED` 跨进程确定性）、`test_receptor_outputs_extra_guards.py` **44 项**（主 Agent 复核补写，其中 35 项纯 stdlib/导入守卫/无 Meeko 报错测试在无 Meeko 环境也执行，9 项 Meeko 对抗测试含原始 JSON `10**400` 与 4500 位整数模板包防崩、代理码/元组键/超深候选重放 UTF-8 安全、对象级字节与对应表篡改、`directory`/`accession` 边界以及主 Agent 独立源重原子多重集与坐标回查 oracle）。在 WSL Meeko 环境主 Agent 复跑前三个子 Agent 测试文件 **282 通过**，四个新测试文件合计 **326 通过、0 跳过**；含协议、链接、Schema 元数据、导入守卫与 AST 网络禁入守卫在内的 WSL 14 文件广泛邻域回归 **1,471 通过、0 跳过、0 失败**。全仓 `ruff check . --no-cache` 通过。干净快照全量结果（源码/测试/Schema 与工作树逐字节一致）：

- WSL2 Ubuntu 原生 ext4 快照锁定 `dev+dock` + R 4.5.2：全量 **8,655 通过、8 跳过、0 失败，退出码 0，用时 501.38 秒**（收集 8,663 = M3.4.4.1 基线 8,336 + 327 精确闭合；`rnp.__file__` 指向快照自身，Rscript 实测 `4.5.2 (2025-10-31)`，CPython 3.12.16、Meeko 0.9.0，快照内 `ruff check . --no-cache` 通过；8 项跳过与基线逐项相同：本地 PubChem/CTD 各 1、PowerShell Windows 专属 4、git 索引不可用 1、本地 R 版本匹配 1）。
- Windows Python 3.12.5 `dev+chem`（无 Meeko，`meeko=None`）独立快照全量：**7,895 通过、43 跳过、0 失败，退出码 0，用时 764.85 秒**（收集 7,938；对账：M3.4.4.1 基线收集 7,786 + 105 模板 Schema + 44 主 Agent 守卫 + 1 Schema 元数据 + 2 个模块级跳过文件各计 1 个收集节点 = 7,938；通过数 `7,754 + 141 = 7,895` 精确闭合；跳过数 `32 + 11 = 43`，其中 39 项 Meeko 缺失跳过（36 项 `Meeko is not installed` + 3 项 `No module named 'meeko'`，含 2 个模块级跳过）+ 4 项 POSIX shell 跳过，本地 PubChem/CTD 与 git 索引 3 项在本机实跑并通过；`meeko=None` 经确认，正式 R 范围仍仅 Linux/WSL R 4.5.2）。两套快照的 `src`/`tests`/`schemas`/`pyproject.toml`/`uv.lock` 与工作树逐文件 SHA-256 全部一致（355 个文件，差异 0）。

**M3.4.5 复核修复（2026-12-31）。** 初验后以合成输入和写出器故障注入复现四类缺陷。以下约束均在返回 `prepared` 前执行。

| 检查 | 实现和阻断条件 |
|---|---|
| B1 修饰残基 | 按链和实体序号合并显式模板决定。允许不同模板 ID 指向同一离线键。缺失映射、键冲突、模板不匹配均阻断。普通组分映射不能覆盖显式决定。 |
| B2 原子身份 | 模板 `atom_name` 数组要求 `uniqueItems: true`。选中源组内的重原子名也不得重复。按索引核对源元素、模板、RDKit、Meeko 和回读 PDB，允许源名与模板名不同。 |
| B3 PDBQT 写出 | 在调用写出器之前保留每行所属残基、模板索引、原子类型和带符号三位小数电荷，写出后重新核对。回读 PDBQT 时检查占用率、温度因子、空白列、名称和类型对齐，并逐行比较类型和电荷。 |
| B4 模板和保留氢 | 写出前后都核对 `input_resname`、`residue_template_key`、原子名顺序、模板索引完整性及元素。按锁定的 Meeko 0.9.0 AD4 类型规则，从模板中氢的邻接元素区分 `HD`（N/O/F/P/S）与 `H`，再按包内 `merge_these_atom_types` 检查每个原子是否应保留。未映射到模板的封端原子必须忽略。 |

这些失败均返回 `blocked` 和 `preparation_failed`，两个输出引用为 `null`，字节均为 `None`，对应表为空。夹具的 65 个源重原子、47 个 H 和 14 个 HD 在不合并、仅合并 H、仅合并 HD、合并两者时分别产生 126、79、112、65 行。当前五个专项文件 **361 项全部通过**。WSL 锁定环境全仓 **8,690 通过、8 跳过、0 失败**。Windows 原生 R 4.6.2 全仓复验有 11 项富集相关失败，M3.4.5 专项无失败。各平台复验记录见[项目计划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)。

**边界。** 本切片只证明合成残基/组分决定与哈希绑定离线模板包在锁定 Meeko 0.9.0/RDKit 工具链下能生成自洽且原子映射闭环的 PDB/PDBQT 双输出：模板包的 SMILES 与原子名由测试显式提供，程序不验证其生物学质子化/互变异构/电荷模型的化学正确性，也不预填任何 G11 科学值；`gasteiger` 电荷只是按模板计算的确定性数值，不作实验电荷或结合有效性声明。`cofactor_policy="retain_all"` 对 kept 辅因子仍因上游无模板名而阻断（M3.4.4 已记录）；源结构中的显式氢坐标不由本切片直接搬运（输入 PDB 只含重原子，氢由绑定模板统一产生）。输出只在内存返回（写盘属 M3.6），`check_links` 的全套记录整合（与配体/盒子/任务等关联）属 M3.4.7，本切片未把新 Schema 加入 `RECORD_SCHEMAS`/`LINK_RECORD_SCHEMAS`，未新增 CLI、依赖或可选 extra，未引入 Vina，G11 未冻结，未做真实体系准备。本节记录的是开发分支上的合成验收结果。

### 3.18 M3.4.6 受体原子映射与逐项互证

2026-12-31，在开发分支 `feat/m346-mapping-crosscheck`（从合并了 M3.4.5 的 `main` 提交 `f22d6d3` 拉出）实现，含 M3.4.6.2 修复，已随 PR #5 合入 `main`（`ea2509e`），未发布（验收记录见[项目规划 §7.3](project-plan.zh-CN.md#73-m3-受体与配体准备)）。本切片先落实准入评估提出的四项 P0（PDB 回读解析收紧、源坐标容差绑定协议、Schema 先行新增映射与互证两份契约、协议新增双输出坐标容差并刷新验收字面量），再实现从冻结 mmCIF 选定实例到受体 PDB 与 PDBQT 原子的独立双向映射（`rnp.docking.receptor_mapping`）和独立回读逐项互证（`rnp.docking.receptor_crosscheck`）。记录整合与 `check_links` 接入属 M3.4.7，磁盘写出属 M3.6；`dock_receptor_preparation.status="prepared"`、映射 `status="mapped"`、互证 `status="passed"` 都只表示本切片合成契约通过，均不等于 G11 冻结后的真实体系准备批准。全程离线合成夹具、纯内存不写盘、不联网、不引入 Vina、不冻结 G11、不做真实体系准备。

#### P0 契约收紧与协议容差变更

- **PDB 回读解析器收紧。** `rnp.docking._receptor_io.parse_pdb_atoms` 现在只接受 1 行或多行定宽 79 列 `ATOM  ` 记录加一个位于末尾且唯一一次的 `END` 行（对应写出器 `"\n".join(pdb_lines) + "\nEND\n"` 的固定格式）。任何以 `TER` 开头的行（含 `TER NOT A REAL RECORD`、规范 `TER` 列或仅含 `TER` 的行）、缺失 `END`、多个 `END`、`END` 后仍有行、空行、非 `ATOM`/`END` 记录、非连续 serial、非空白 altloc 或畸形字段均抛带行号（缺 `END` 时报告总行数）的 `ValueError`。M3.4.5 原有测试中两处依赖宽松行为的回读用例已改为按固定契约携带 `END\n` 且不含 `TER`，并扩充 `missing-end`、`ter-between-atoms`、`ter-garbage`、`ter-instead-of-end` 反例；独立专项 `test_receptor_io_pdb_strict.py` 另覆盖正反例。
- **源坐标容差绑定协议。** `prepare_receptor` 原先在 `atom correspondence` 中用硬编码逐轴最大差 `0.0011` Å 判断源坐标偏差，现改为在 `validate_protocol` 之后、工具链检查与任何文件 I/O 之前校验 `tolerances.prepared_coordinate_angstrom` 必须是有限正数（非 `bool`；超大整数转浮点溢出同样拒绝并抛 `InputError`），并在 `_generate_outputs` 中改用**欧氏距离** `sqrt(dx^2+dy^2+dz^2)` 判定，`deviation <= tolerance`（等于上限算通过）才保留源重原子对应；超限返回 `blocked`（`preparation_failed`），问题文本注明 `tolerances.prepared_coordinate_angstrom` 与实测偏差。M3.4.5 的 PDB/PDBQT 字节本身不变。
- **新增必填协议容差 `tolerances.receptor_output_coordinate_angstrom`。** `docking_protocol.schema.json` 的 `tolerances` 增加第 5 个**必填**字段 `receptor_output_coordinate_angstrom`（`positive_number`），`protocol.py` 交叉字段检查进一步要求 `0 < value < 0.001`（有限非 `bool` 数值；拒绝缺项、`0`、`0.001`、负数、`True`、`NaN`、`Infinity`、字符串）。`0.0005` 是合成候选值（`synthetic_protocol()` 默认 `0.0005`）。两份输出坐标均为三位小数（最小刻度 `0.001` Å），因此 `<0.001` 的正容差在数学上等价于“回读坐标必须一致”，同时保留正数容差与边界测试能力；它是固定输出格式的性质，**不是 G11 科学参数**，也绝不使用 `score_abs`、`pose_coordinate_angstrom` 或 `pose_heavy_atom_rmsd_angstrom`。
- **协议 ID 与验收字面量对账刷新。** 按“每个对象 `required == list(properties)`、无默认值”约定，新增必填字段改变了所有派生自 `synthetic_protocol()` 的 `protocol_id`（未发布阶段允许；基线 `PROT-baf6c320...` → 新 `PROT-53847ce6...`）。采用与 M3.4.5 相同的隔离快照外部 oracle 对账：在未修改的 M3.4.5 合并快照（`main` `f22d6d3`）与修改后快照上分别导出互证与整合验收摘要，掩蔽含 `PROT-` 派生值的字段后逐格比较——28 格互证摘要共 1,484 个未掩蔽字段全部一致（仅 28 个 `report_sha256` 变化），29 格整合摘要共 261 个未掩蔽字段全部一致（仅 29 个 `ligand_sha256`、29 个 `mapping_sha256`、29 个 `cross_check_sha256` 变化），PDBQT、SDF 与重建哈希完全不变；将修改后记录中的 `protocol_id` 还原为基线值后重算规范 JSON 摘要，可逐位复现基线全部 28 个互证报告摘要与 87 个配体/映射/互证记录摘要。据此同步刷新了 `dock_crosscheck_acceptance.py` 和 `dock_integration_acceptance.py` 的字面量与 `OVERALL_SHA256`（新值分别为 `48c93e5ee5d3cdb4542741f664c342f18546f4bacf15b60484ac018f50406a5a` 与 `446e461d9727742d81a7b3b7c13df5f0037b9b8f3cdd627af35ac2e8d79d252a`，文件头注释记录了对账过程），`test_docking_crosscheck_acceptance.py` 与 `test_docking_integration_acceptance.py` 合跑 66 项通过。**外部手写协议升级时需显式补上 `"tolerances": {"receptor_output_coordinate_angstrom": 0.0005, ...}`**，否则协议 Schema 校验报缺字段。

#### Schema 与导出边界

- 新增两份独立闭合 Draft 2020-12 `1.0` Schema：`dock_receptor_atom_mapping`（20 个必填顶层字段，映射行 27 个必填字段，`$defs.reason_code` 11 码封闭词表）与 `dock_receptor_cross_check`（14 个必填顶层字段，`checks` 恰为八项封闭键，`$defs.reason_code` 16 码封闭词表）。两者均满足 `additionalProperties: false`、`required == list(properties)`、无默认值，通过 `Draft202012Validator.check_schema` 与 `test_schema_metadata.py`。与既有配体专用的 `dock_atom_mapping`、`dock_cross_check`（绑定 `ligand_source`/`conformer_id`/SDF/REMARK）分开，不混用；两者自 M3.4.7 起加入 `LINK_RECORD_SCHEMAS`，原 `RECORD_SCHEMAS` 不变。记录中的 `reason_codes` 按 Schema 枚举顺序排序去重是运行时约束。
- 导出（均从 `rnp.docking` 根包导出）：
  - `rnp.docking.receptor_mapping`：`RECEPTOR_MAPPING_REASON_CODES`（11 码元组）、`ReceptorAtomMapping`（`record`、`problems`、`status` 属性）、`mapping_snapshot_sha256`、`build_receptor_mapping`、`replay_receptor_mapping`。
  - `rnp.docking.receptor_crosscheck`：`RECEPTOR_CROSS_CHECK_REASON_CODES`（16 码元组）、`CROSS_CHECK_NAMES`（8 项检查名有序元组）、`ReceptorCrossCheck`（`record`、`problems`、`status` 属性）、`cross_check_receptor_outputs`。
- 两个模块顶层只导入标准库和 `rnp` 内部离线模块，Meeko/RDKit 均在函数内延迟导入；`test_dock_dependencies.py` 的全模块阻断导入测试（`sys.modules` 置 `None` 阻断 Meeko/RDKit/SciPy/Gemmi/tqdm）与独立子进程阻断导入测试均通过。不写盘、不读墙钟时间。

#### 独立双向映射（`build_receptor_mapping` / `replay_receptor_mapping`）

`build_receptor_mapping(directory, *, pdb_bytes, pdbqt_bytes, ...)` 的其余关键字参数与 `prepare_receptor` 完全相同（由上游候选 `component_candidate`、`residue_candidate`、`rule_bytes`、模板包 `template_bytes` 等构成）。它在 I/O 前检查协议、`receptor_template_rule` 非空、非空 `bytes` 类型的 `pdb_bytes`/`pdbqt_bytes`（`str`/`bytearray`/空字节抛 `InputError`）、路径型 `directory`、规范 UniProt `accession` 和 UTF-8 可编码 `assembly_id`；随后完整重放上游组分与残基决定并重核采集记录与结构文件 SHA-256。它不调用 `prepare_receptor` 的输出对应表，也不读取 `ReceptorPreparation.atom_correspondence` 或 Meeko `molsetup` 作为映射真值，而是对传入的 `pdb_bytes` 与 `pdbqt_bytes` 独立做严格解析，再结合源规划函数与绑定模板包重建映射：

- **源定位与排除项。** 源重原子用 1 起 `_atom_site` 行序 `source_row_index`（稳定存在）与 `source_atom_id`（`_atom_site.id`，`.`/`?`/缺失归一为空）定位，同时保存未舍入的源 `source_coord{x,y,z}`、源名 `source_atom_name`（允许与模板改名后的 `atom_name` 不同；互证从重放计划与模板包的锁定 Meeko 重算中独立解析对应）、`source_altloc_id`、完整残基定位（`residue_kind`、蛋白用 `(label_asym_id, entity_seq_id)`，非蛋白用 `(label_asym_id, auth_asym_id, auth_seq_num, ins_code)` 与 `comp_id`）和 `meeko_key`、可空 `template_id`、`pdbqt_atom_type`、`element`。`chain_map` 显式给出 `(label_asym_id, auth_asym_id, entity_id, output_chain)` 双向唯一对应；被移除组分、原位对照 `separated`、未选中 altloc 和源显式氢不进入保留映射，非重原子数另计 `excluded_source_atoms`。
- **双输出索引与闭环。** 每个输出行对应一个映射行，分别记录 `pdb_row_index`/`pdb_serial`/`pdb_altloc_id`（常量 `""`）与 `pdbqt_row_index`/`pdbqt_serial`/`pdbqt_altloc_id`（常量 `""`）。**源 altloc 契约**：`source_altloc_id` 等于已决定的选择（公共原子为 `""`，选中 altloc 残基为已决定的 `selected_altloc`），而输出 PDB 与 PDBQT 的 altloc 列按 M3.4.5 固定格式统一归一为空（`""`），二者按契约解释，不做源字符直接等于输出空白字符的比较。`source_to_pdb`/`source_to_pdbqt` 把源行号（字符串键）映射到输出 serial；`pdb_to_source`/`pdbqt_to_source` 是 0 起数组（下标为行序减一，源重原子填源行号、模板新增氢填 `null`）；`pdb_to_pdbqt` 给出对应 PDBQT serial。所有索引在返回 `mapped` 前做正逆闭环核对。
- **氢、母原子与合并氢计数。** 母原子关系从哈希绑定模板包解码出的模板分子键合图独立推出（模板氢原子唯一相邻的重原子即母原子；AD4 类型按母原子元素区分 `HD`——N/O/F/P/S——与其余 `H`，再按 `mk_prep.merge_these_atom_types` 判断是否合并，不读取 PDBQT 不存在的 REMARK 氢归属表）。`role` 为 `source_heavy_atom` 时 `owner_*` 三字段为 `null`；为 `template_added_hydrogen` 时 `owner_source_row_index`/`owner_pdb_serial`/`owner_pdbqt_serial` 必填并指向同残基的母原子映射（由于源结构中的显式氢不送入 Meeko，氢行没有源 mmCIF 氢坐标，其 `source_coord` 按 Schema 说明记录回读 PDB 中该氢行坐标，`source_atom_name` 记模板氢名，`source_atom_id` 为 `null`，`source_altloc_id` 为空，`source_row_index` 记母原子源行号；互证逐项核对上述声明）。被 `merge_these_atom_types` 合并不进入输出的氢列入 `hydrogen_accounting.merged_hydrogens`（母原子源行号、`meeko_key`、模板原子名与 AD4 类型）并计入 `atom_counts.merged_hydrogens_not_in_output`，不占 PDB/PDBQT 序号。
- **状态与重放。** `status` 为 `mapped`（`reason_codes=[]`、`problems=()`，带两个输出文件 `path`+`sha256`）或 `blocked`（`reason_codes` 非空且按枚举序排列，`mappings` 与全部索引/合并氢表清空、`outputs` 为 `null`，`problems` 非空）。只在仍能建立完整双输出对应时保留 `mapped`（例如单文件坐标微移或部分单文件改动仍保持行对应关系时，留待互证按冻结源独立判失败）；源重原子在两份输出中均缺失/错位、跨实例或残基身份无法对应、两份字节不可读、氢归属无法解析等返回 `blocked`，绝不抛裸 `ValueError`/`TypeError`。`mapping_sha256` 是对 `{chain_map, mappings, source_to_pdb, source_to_pdbqt, pdb_to_source, pdbqt_to_source, pdb_to_pdbqt, hydrogen_accounting}` 八字段规范 JSON（UTF-8、`sort_keys=True`、`separators=(",", ":")`、`ensure_ascii=False`）的 SHA-256；互证使用同一规范化重算。`replay_receptor_mapping` 从原始输入完整重算，核对 `ReceptorAtomMapping` 对象的 `.status`/`.problems` 或普通映射记录本身（含 `MappingProxyType`），先做数值守卫和 Schema 校验，再按规范 JSON 逐叶比较（区分 `True` 与 `1`），任何差异抛带字段路径的 `InputError`。

#### 独立逐项互证（`cross_check_receptor_outputs`）

`cross_check_receptor_outputs(directory, *, pdb_bytes, pdbqt_bytes, mapping, ...)` 先校验协议（`validate_protocol` 已强制双输出容差 `<0.001`）、支持策略、入口参数、`pdb_bytes`/`pdbqt_bytes` 非空 `bytes` 以及 `mapping` 的形状（非 `Mapping` 或不通过 `dock_receptor_atom_mapping` Schema/数值守卫抛 `InputError`），再完整重放上游决定、核对冻结结构哈希并独立解析两份字节，从不 import 或信任 `receptor_mapping` 的运行时内部状态：

- **总状态与证据纪律。** `status ∈ {passed, failed, not_evaluable}`。八项检查每项独立给出 `verdict`、`reason_codes`（枚举序排序去重）、`differences`（最多列 50 条唯一字符串）与真实差异总数 `difference_count` 以及固定闭合形状的 `evidence`；`passed` 要求空 `reason_codes`/空 `differences`/`difference_count=0`，`failed` 要求至少一个理由码和差异且如实记录，`not_evaluable` 要求非空理由码、`difference_count=0` 且绝不提升为 `passed`。顶层 `reason_codes` 是八项检查与 `coordinates` 理由码的枚举序并集；任一检查失败则整体 `failed`，无失败但有不可评估项则整体 `not_evaluable`，全部通过才 `passed`（`problems` 为 `()`；非 `passed` 时 `problems` 给出按固定顺序排列的各项原因摘要）。输出字节不可解析时整体 `not_evaluable`（`output_bytes_unreadable`）；上游决定阻断或 `mapping` 为 Schema 合法的 `blocked` 记录时，`index_closure` 记 `not_evaluable`（采用映射理由码），其余能直接对冻结源/模板与回读文件评估的检查仍独立运行——文件或坐标与冻结源/模板不符即判 `failed` 并给出具体差异原因，干净文件在可评估项上如实记 `passed`，整体因 `index_closure` 为 `not_evaluable`（且无失败项时）记 `not_evaluable`。映射 `mapping_sha256` 与八字段快照不符，或映射记录的元数据/输出 SHA-256 与被检查字节不符时，相关检查记 `mapping_record_invalid` 并判失败。
- **八项固定检查：**

| 检查键 | 独立核验内容 | 主要失败理由码 |
|---|---|---|
| `source_heavy_atom_bijection` | 冻结 mmCIF 与上游决定推出的每个保留源重原子在两份回读输出中各恰匹配一次；被排除源原子不在输出中出现，输出中无多余来源不明的重原子 | `source_heavy_atom_unmapped`、`excluded_source_atom_present` |
| `index_closure` | 映射记录正逆索引（`source_to_pdb`/`source_to_pdbqt` 与 `pdb_to_source`/`pdbqt_to_source`）互逆、`pdb_to_pdbqt` 为双射且与 `mappings` 行一致、索引不越界不重复，映射行声明与独立回读的 PDB/PDBQT 行一致 | `index_not_closed`、`mapping_record_invalid` |
| `residue_component_identity` | 回读两文件每行的 `(chain, resnum, icode, resname)` 属于已决定保留的残基/组分且链实例一致，`chain_map` 双向唯一 | `residue_identity_mismatch`、`chain_map_not_bijective` |
| `altloc_consistency` | 源选择 altloc 与已决定 `selected_altloc` 一致，输出 altloc 两文件归一为空 | `altloc_mismatch` |
| `hydrogen_owners_and_merge_counts` | 输出中的模板氢恰为绑定模板键合图与锁定 Meeko AD4 类型及合并策略推出的非合并氢集合，母原子在同一残基且 `owner_*` 指向正确母原子，被合并的氢不在输出中出现且合并计数一致；每个模板氢映射行的 `source_coord`/`source_atom_name`/`source_atom_id`/`source_altloc_id`/`element` 声明与回读 PDB 行和模板一致 | `hydrogen_owner_unresolved`、`atom_count_mismatch`、`template_identity_mismatch` |
| `template_identity` | 每残基 `meeko_key` 与 `template_id` 同上游决定和绑定 `template_map`/`comp_id_templates` 一致，PDB 原子名集合与 PDBQT AD4 原子类型与“重放计划 + 模板包在锁定 Meeko 下重算的模板期望”一致（允许模板重命名重原子） | `template_identity_mismatch` |
| `atom_counts` | 源重原子数、回读 PDB 行数、回读 PDBQT 行数、模板新增氢数及映射声明计数彼此闭合 | `atom_count_mismatch` |
| `coordinate_comparison` | 独立按源重原子与模板归属配对计算三组欧氏距离的最大偏差：源↔PDB、源↔PDBQT（上限 `tolerances.prepared_coordinate_angstrom`）与回读 PDB↔PDBQT（上限 `tolerances.receptor_output_coordinate_angstrom`）；等于上限通过，超差如实报告最大偏差绝不夹断到容差内 | `coordinate_mismatch_source_to_pdb`、`coordinate_mismatch_source_to_pdbqt`、`coordinate_mismatch_pdb_to_pdbqt` |

顶层 `coordinates` 另存 `compared_atoms`、三组实测最大偏差（可空于不可评估）与两份声明容差。跨实例换号、单文件原子换位或改名、单文件坐标移动 1 个最小刻度（`0.001` Å，大于 `0.0005` 候选容差）等反例即使重新生成对应映射或重算 `mapping_sha256` 也会被互证判为 `failed`（见专项测试）。

**复核修复（M3.4.6.1，2026-12-31）。** 针对 M3.4.6 初验后的独立复核，修正四类缺口并补充回归测试（`tests/unit/test_receptor_crosscheck_fixes.py`，10 项）：

1. **模板重命名重原子与 AD4 类型。** 互证不再用源名猜测模板名，也不再用简化启发式猜 AD4 类型；它从重放的输入计划与哈希绑定模板包出发，在锁定 Meeko 版本下独立重算每个模板原子的 AD4 类型和“模板原子 ↔ 源 `written_atoms` 索引”对应，再与回读的 PDB/PDBQT 行逐项比较。因此 `source_atom_name` 与模板改名的 `atom_name` 不同时仍可互证通过（旧实现误判 `source_heavy_atom_unmapped`/`template_identity_mismatch`/`hydrogen_owner_unresolved`），伯胺/腈氮或非硫醚硫（如脱氢半胱氨酸 `S-`）等模板也按 Meeko 锁定 `ad4_types` 规则得到正确期望类型（旧实现分别误期望 `N`/`SA`）。该重算只读取冻结输入计划、协议与模板包字节，不读取调用方提供的 PDB/PDBQT 字节或映射记录。
2. **映射规范摘要统一。** 互证重算 `mapping_sha256` 使用与映射库相同的规范 JSON（UTF-8、`ensure_ascii=False`、`sort_keys=True`、`separators=(",", ":")`、`allow_nan=False`）；含非 ASCII `_atom_site.id`（如 `Café`）的合法映射不再被误判 `mapping_record_invalid`，而按旧 `ensure_ascii=True` 计算的摘要会被拒绝。无法规范化（如孤立代理码）的映射摘要重算按 `mapping_record_invalid` 失败。
3. **模板新增氢映射行声明与固定输出路径。** `hydrogen_owners_and_merge_counts` 现在同时核对每条 `template_added_hydrogen` 映射行的 `source_coord` 等于独立回读 PDB 氢行坐标、`source_atom_name` 等于绑定模板氢名、`source_atom_id` 为 `null`、`source_altloc_id` 为空、`element` 与模板氢期望一致；`_mapping_metadata_problems` 要求映射 `outputs.receptor_pdb.path`/`outputs.receptor_pdbqt.path` 为固定契约路径 `receptor/receptor.pdb` 与 `receptor/receptor.pdbqt`。伪造这些字段并重算摘要的记录由 `passed` 转为 `failed`。
4. **输入字节类型严格一致。** 互证与映射库一样要求 `pdb_bytes`/`pdbqt_bytes` 为非空、精确 `bytes`（拒绝 `bytes` 子类），与映射侧 `type(value) is bytes` 对齐。

#### M3.4.6.2 映射与互证边界复核

2026-12-31，开发分支上的合成修复。沿用现有两份记录 Schema、协议字段、理由码和八项检查。

1. **坐标容差。** 准备、映射和互证共用 `_receptor_io.coordinate_distance`。将已解析数值的最短往返十进制表示转为 `Decimal`，在独立的 50 位精度上下文中计算三轴差、平方和与平方根，再转为浮点数用于判定和记录。源坐标保留解析后的精度，不预先舍入到输出的三位小数。源容差为 `0.001` Å 时，两个输出同步从 `1.187` 移至 `1.186` 或 `1.188` 均在等限内。若只改一份输出，哪怕双输出容差取 `math.nextafter(0.001, 0)`，两种方向均判 `coordinate_mismatch_pdb_to_pdbqt`，实测最大偏差均为 `0.001` Å。
2. **运行环境。** `build_receptor_mapping`、经它重算的 `replay_receptor_mapping` 和 `cross_check_receptor_outputs` 与 `prepare_receptor` 复用工具链检查。在读取冻结目录前，核对已安装的 Meeko 与 RDKit 版本是否符合协议的 `tool_versions`。不一致时抛出带字段位置的 `InputError`，即使已按该协议重新生成上游决定也不放行。仅导入库仍无需安装 `dock`。
3. **索引类型。** JSON Schema 的 `integer` 接受数值为整数的 `1.0`。互证在 Schema 校验后额外要求映射行的源行号、残基序号、母原子引用、PDB/PDBQT 行号与 serial、各正逆索引值及合并氢母原子行号使用 Python `int`。契约允许的 `null` 保留。浮点索引即使重算摘要也会在访问数组前触发标明字段路径的 `InputError`。
4. **模板改名。** 对每个保留的重原子，在同一残基的两份输出中分别查找元素相符且坐标在源容差内的唯一候选。多个候选或复用同一行均阻断。无候选时才按唯一同名行保留可定位的单文件差异，仍要求两份输出行号一致且至少一份坐标在限内。氢的母原子按映射后的输出名称查找，源名不参与模板母原子查找。合成 ALA 的 `CA ↔ CB` 和 `CA → CB、CB → CX` 均可重放，`HA` 和 `HB1/HB2/HB3` 分别归属原始 CA 和 CB。独立互证仍按绑定模板检查输出名称和母原子。

#### 已知边界与未声明能力

- **部分电荷边界：** PDB 不含部分电荷，M3.4.6 不在 PDB 与 PDBQT 之间发明电荷比较，也不在互证中重跑 Gasteiger 模型。PDBQT 部分电荷的精确一致性由 M3.4.5 写出器前后核对与 `replay_receptor_preparation` 重算保证；在 M3.4.6 互证中，若只改 PDBQT 电荷而映射仍绑定原字节，输出 SHA-256 绑定会判 `mapping_record_invalid`；若调用方对改过的字节重新生成自洽映射且其余原子/模板事实不变，纯电荷改动不在八项检查的判定范围内（每个报告 `notes` 均明示此边界）。AD4 原子类型（含氢 `H`/`HD`）在 `template_identity` 中对照模板核验。
- **不声称科学验证：** 映射与互证只证明给定输出字节在固定格式、原子身份、坐标与模板归属上与冻结输入及协议决定一致；不证明质子化/互变异构在生物学上正确，不构成结合、活性或实验机制验证。G11 候选科学参数与 Q10 重跑容差均未冻结，M3.4.7 已把受体映射/互证/准备记录整合进 `check_links` 全套跨表检查。

### 3.19 M3.4.7 受体记录整合与合成验收

已通过 PR #6 合入 `main`（`7de81e0`），未发布。以下为当前整合契约，前文各切片的独立验收记录保留当时的接入状态。只接受 `confirmation_source.source_type=synthetic_fixture`。库在内存返回结果，不写文件，不生成任务或盒子。

**入口与重放。** 从 `rnp.docking` 导入以下函数。`inputs` 沿用 §3.17 的协议、身份、组装体、链声明、组分分类、原位对照、规则原件和模板包参数。可以省去 `component_candidate`、`residue_candidate` 让库重新生成决定。提供候选时，必须先通过对应阶段的重放。

```python
from rnp.docking import check_links, integrate_receptor_preparation, replay_receptor_integration

result = integrate_receptor_preparation(directory, **inputs)
check_links(inputs["protocol"], result.link_records())
verified = replay_receptor_integration(directory, candidate=result, **inputs)
if verified.status == "blocked":
    print(verified.reason_codes, verified.problems)
```

**证据与摘要。** `ReceptorIntegration.stages` 按 Schema 名保存显式组装体、组分决定、残基决定、受体准备，以及有双输出时的原子映射和逐项互证。`record` 符合闭合的 [dock_receptor_integration 1.0](../schemas/dock_receptor_integration.schema.json)。`record_sha256` 逐份绑定最终阶段记录（UTF-8 JSON、键排序、紧凑分隔符、不转义非 ASCII、禁止非有限数）。`declared_chains_sha256` 同法绑定声明序列，省略按空列表处理。`rule_hashes` 按规则 ID 和版本排序，覆盖所传全部原件，包括当前策略未使用的规则。`template_sha256` 绑定模板包原始字节。二进制文件均按原字节计算 SHA-256。

| 条件 | 最终准备记录与整合结果 | 可用输出 |
|---|---|---|
| 上游全部通过，规则和模板绑定一致，映射 `mapped`，八项检查和坐标均通过 | `prepared`，理由为空 | `outputs` 绑定路径和摘要，`pdb`、`pdbqt` 为精确字节 |
| 上游阻断，未产生双输出 | `blocked`，映射与互证均省略，两份摘要均为 `null` | 汇总引用均为 `null`，字节均为 `None` |
| 已生成双输出但后续阻断 | 准备记录改为 `blocked`，记 `preparation_failed`，保留诊断引用、映射与互证 | 汇总引用均为 `null`，字节均为 `None` |

`reason_codes` 是各阶段理由及适用的 `rule_bytes_mismatch`、`template_bytes_mismatch` 的去重字典序并集。`problems` 保留诊断。非法输入、失效候选或不一致的链接抛出 `InputError`。合法的阻断记录可以重放成功，调用者仍须检查状态。

**两种检查的边界。** `link_records()` 返回独立副本。`check_links` 维持原五类 `RECORD_SCHEMAS` 和原七类链接输入的兼容性，`LINK_RECORD_SCHEMAS` 扩至 13 类。仅有旧准备记录时沿用历史规则。提交整合证据时按 `(receptor_id, assembly_id)` 分组，按摘要关联可共享的组装体，拒绝缺件、重复、游离证据、协议或输出不一致、索引不闭合、计数或判定冲突。`prepared` 任务不得引用 `blocked` 受体。此检查不读取原件。要验证真实字节对应关系，必须以冻结获取目录和原始输入运行完整重放，逐一比较汇总、阶段记录、诊断及双输出字节。

**独立复核后的跨表约束。** 即使重新计算映射、互证和整合摘要，以下矛盾仍须由 `check_links` 拒绝。

- 已枚举的组装体实例须能分解为蛋白链与其他实例，保留链须符合链策略。按 `(label_asym_id, comp_id)` 对照组装体的非蛋白组分清单与组分决定。该清单没有残基出现次数，逐实例完整性仍由冻结原件重放验证。
- 映射链的 `entity_id` 必须与对应的组装体实例一致，包含保留的辅因子链。
- 同一残基的所有原子须共用模板 ID 与 Meeko 键。显式质子化、非标准残基及辅因子模板决定须在映射中有对应位置，模板 ID 必须符合该位置的显式选择。
- 上游阻断且无双输出时，按准备记录的行级条件推导理由。若无可直接表示的理由或存在准备词表外的残基理由，补入 `preparation_failed`。禁止通过同步修改摘要和理由并集增删准备理由。

仅从记录无法核实源坐标是否等于冻结结构中的坐标。修改源坐标后重算全部摘要可能通过链接检查，完整重放仍会拒绝。两个入口的区别已由回归测试覆盖。

合成验收只覆盖工程一致性。它不确认化学模型、结合或疗效，不冻结 G11 或 Q10，不进入 M3.5、Vina 或真实体系准备。

### 3.20 M3.5 合成搜索盒

已随 PR #7 合入 `main`（`8ec42ad`），未发布。仅接受 `synthetic_fixture`，在内存计算，不写盘、不生成任务、不调用 Vina。依赖沿用 M3.3 和 M3.4 的 `dock` 环境。所有协议数值均为合成测试值，G11 尚未冻结。

**输入与调用。** `directory` 是冻结的合成获取目录。`receptor_inputs` 是 §3.19 使用的关键字参数（含协议），`receptor` 是相应整合结果。每个配体包传入 M3.3 的 `preparation` 和 `pdbqt` 对象，按需传入 `source_atoms`、`directory`、`pdbqt_path`。传入完整的待检查构象列表，按来源、状态和构象唯一标识排序。调用方显式提供合成口袋标识和位点证据类型，库不自行推断或审批 G10。

```python
from rnp.docking import build_search_box, check_links, replay_search_box

inputs = dict(
    receptor=receptor,
    receptor_inputs=receptor_inputs,
    pocket_id="P1",
    site_evidence_type="native_ligand",
    ligands=[dict(preparation=preparation, pdbqt=pdbqt)],
)
box = build_search_box(directory, **inputs)
check_links(receptor_inputs["protocol"], box.link_records())
verified = replay_search_box(directory, candidate=box, **inputs)
if verified.status == "blocked":
    print(verified.reason_codes)
```

**依据原子。** 先完整重放受体并要求 `prepared`。`native_ligand` 按唯一 `separated` 对照的组分、链实例、作者链、残基号和插入码回读冻结 mmCIF，以原位重原子为依据。拒绝重复原子名、未消解的对照替代构象或混入残基选择。`literature` 和 `pocket_detection` 要求非空 `residues`，如 `[dict(label_asym_id="A", auth_seq_num=1, ins_code="", residue="ALA")]`。逐一解析到保留蛋白链上选定的源重原子，拒绝重复、缺失、歧义或身份冲突。坐标取自重放后的源映射，排除模板新增氢。

**依据完整性（独立复核）。** 若冻结文件的 `_chem_comp_atom` 含目标组分条目，要求该组分的原子名唯一，重原子名与元素逐一匹配分离对照的 `_atom_site` 观测，排除 H、D、T。缺失、多余、元素不符或重复均拒绝。若没有目标组分字典条目，沿用旧合成夹具的已观测重原子口径，无法推断未观测的化学原子。新增必填 `control_inventory` 在原位盒中按原子名保存名称和元素，残基盒中为 `null`。此开发版 Schema 仍为 `1.0`，初验版缺少该字段的整合证据需由原件重建。

**几何与容纳。** 计算轴对齐包围盒，单位 Å。对原位重原子和位点映射所指的源行，先核对原始 mmCIF 十进制坐标与内存数值的十进制表示。若转换丢失精度则拒绝并报告源行和坐标列，即使舍入后的数值刚好落在允许边界。按十进制表示转为精确分数，再转换为可往返的 JSON 数值。不可无损表示的结果抛出 `InputError`。按协议选择算法和参数，三个轴分别计算。

- 中心为 `(min + max) / 2`，边长为 `max - min + 2 × padding`。各面外扩 6 Å 时，合成对照的两点 (66, 132, 198)、(67, 134, 201) 得中心 (66.5, 133, 199.5)，尺寸 (13, 14, 15)。
- 每个配体重新执行 M3.3 整合，按通过检查的 PDBQT 全部输出原子（含保留氢）计算当前构象各轴跨度。沿用既有合成样例的每侧余量口径，剩余量为 `(边长 - 跨度) / 2 - ligand_clearance_angstrom`。恰为零允许，小于零的轴按 x、y、z 排列，逐构象记 `exceeds_box`，整盒记 `ligand_exceeds_box`。该检查不保证任意旋转下均可容纳。
- M3.5 只接受 `block_over_threshold`，不提高采样预算。候选策略下最大边长恰为 30 Å 允许，超过 30 至 40 Å（含）记 `box_oversize_blocked`，超过 40 Å 记 `box_exceeds_max_side`。硬上限理由优先，配体超限理由可以同时保留。

**证据与失败处理。** `SearchBox.record` 沿用 `dock_box`。`evidence` 符合 [dock_box_evidence](../schemas/dock_box_evidence.schema.json)，绑定协议、受体、组装体、口袋和三份规范 JSON 摘要（算法同 §3.19），分别覆盖盒记录、受体整合摘要、有序配体准备记录列表。输入无效、上游阻断或构象重复时抛出 `InputError`。几何或容纳超限返回可复核的 `blocked` 记录，禁止作为已准备任务的输入。

`link_records()` 给出独立副本。`check_links` 对搭配整合受体的盒要求配套证据，核对全部所给配体的覆盖、位点映射、几何、余量、摘要、状态和任务引用。每组输入应包含适用于该组盒的同一套配体。旧版单独的准备记录仍按历史规则检查。跨表检查按配体输出的 PDBQT SHA-256 关联 `dock_pdbqt_rebuild.structure.atoms`，从全部写出原子重新计算跨度，不直接采用容纳行的声明值。只改跨度、余量与盒摘要会被拒绝。原位原子清单与盒记录也须一致。若相互关联的证据被一起改写，仅靠记录不能验证来源，须调用完整重放。测试覆盖同步平移原位坐标及中心并重算摘要后，跨表一致但原件重放拒绝的情形。

### 3.21 M3.6 合成准备命令

`feat/m36-dock-prepare` 从 `8ec42ad` 拉出。命令仅用于离线合成夹具，未发布。沿用 Linux/WSL2 x86_64 CPython 3.12 与锁定的 `dock` extra。下面的路径代表同一次合成审核的输入。可运行末尾的测试，在临时目录生成完整示例。

```bash
uv sync --frozen --extra dev --extra dock --python 3.12
uv run --no-sync rnp dock prepare --config run.yaml --review results/demo/receptors_review \
  --protocol protocol.json --plan plan.json --out results/demo/prepare-v1
uv run --no-sync pytest -q tests/unit/test_dock_prepare_cli.py tests/unit/test_prepare_audit.py
```

**输入和准入**

- [计划 Schema](../schemas/dock_prepare_plan.schema.json) 要求 `schema_version="1.0"` 和 `source_type="synthetic_fixture"`。协议的 `confirmation_source.source_type` 也必须是 `synthetic_fixture`，搜索盒策略限 `block_over_threshold`。声明仅表明输入用途，无法鉴定数据是否确属合成。禁止用真实体系替换夹具。
- `review_manifest_sha256`、`acquisition_record_sha256` 和 `protocol_sha256` 分别锁定 G10 的 `run_manifest.json`、上游获取记录和协议文件原始字节。沿已审核的父清单找到获取目录，重放完整 G10，拒绝部分审核和冻结文件漂移。
- `rules` 列出协议使用的受体规则和模板。每项给出 `rule_id`、`rule_version`、`path`、`sha256`。相对路径从计划所在目录解析，解析后不得越界。规则集合与内容摘要须和协议一致。
- `combinations` 精确覆盖全部 `included` 的 `pair_id` 与 `receptor_id` 组合，每组一次。逐组明确 `component_classes` 和布尔值 `include_native_reference`。候选取自审核链已绑定的 `reviewed_pairs.tsv` 与 `compound_structures.tsv`，按成分和结构标识匹配唯一登记行，用 RDKit 复核 InChIKey、立体状态并计算电荷和片段数。这里使用该次审核的登记快照，不查询实时注册表。可选原位对照只从对应冻结结构读取。

**任务与输出**

每个来源按协议的嵌入种子展开。任务号取组合、组装体、口袋、协议、来源、配体状态和构象标识的规范 JSON 摘要前 12 位，前缀为 `TASK-`。每个任务独立检查受体、配体、映射与互证，通过后按本构象计算搜索盒和容纳性。一个构象阻断不会取消其他构象。尚无盒子的早期阻断保留已有阶段证据，分别校验任务 Schema 与已有记录的关联。已生成盒子的任务同时参加关联检查。所有阻断任务均保留原因码，`input_files` 为空。

- 以 `tasks/<task_id>/` 为相对路径基准，保存各阶段 JSON 和可用文件。可运行输入引用受体 PDB/PDBQT、配体 SDF/PDBQT 和 `atom_map.json`，另以 `box_sha256` 绑定 `box.json`。
- 根目录按任务号排序写出 14 类 `dock_*.jsonl`。共享证据按任务重复，缺失阶段无行，禁止按行号跨表拼接。以任务目录为关联检查单元。审计的受体和配体计数均按记录行统计。
- `dock_prepare_audit.json` 记录父阶段、输入、协议身份、主表摘要、工具版本、可定位二进制哈希和分类统计。纯 Python 包的二进制字段可为空。`run_manifest.json` 的 `references` 以 `output:<相对路径>` 记录其余全部文件的 SHA-256，清单自身除外。时间、运行标识和路径单独核对。
- 在目标所在文件系统临时写出，按计算记录独立核对暂存任务、文件与根目录各表，再复核清单和输入摘要，最后重命名发布。拒绝覆盖，不提供强制选项。全部准备返回 0（`complete`），任何任务阻断返回 3（`partial`，保留证据），输入、依赖、哈希或写入错误返回 2 且不发布。下游不得默认接纳 `partial`。

**独立复核后的发布约束（2027-01-02）**

1. 每个任务返回后，按请求的组合、来源、协议与嵌入种子复核身份，重算任务号，并与本组共用的完整受体记录逐项比对。拒绝重复任务号。
2. 受体或配体已阻断时不建盒。对已有盒子的任务再合并盒子原因。任务状态、排序去重后的原因码与盒摘要必须和上游一致。受体互证失败时，底层准备记录中的文件摘要仅供诊断。核对实际文件时以受体整合记录为准，不发布失效的受体文件。
3. 写出前保留清单内容，写出后独立核对全部字段。拒绝暂存树中的符号链接和多硬链接文件。重新解析命令路径和规则路径，拒绝执行中改指，即使替代文件内容相同。
4. Linux 通过 `renameat2(RENAME_NOREPLACE)` 一次性发布。缺少该接口或文件系统不支持时拒绝发布。Windows 探索环境使用拒绝覆盖的目录重命名。这个保证针对目标目录名，不提供对整个输入文件系统的事务隔离。调用方须保持父目录稳定。

本阶段未冻结 G11，未进入 M3.7，不引入或调用 Vina。`prepared` 仅表示合成任务具备契约要求的文件，不能推断结合或实验效果。

## 4. 执行与复现

每个任务保存 run ID、pair/receptor/ligand_state/conformer、实际命令、输入/输出 SHA256、
Vina 二进制版本/哈希、准备工具/环境、评分函数、盒子、seed、CPU、
exhaustiveness、num_modes、energy_range、开始/结束时间、退出状态、stdout/stderr。
额外参数和受体柔性设置必须原样记录；CPU 不是有效性证据，seed 也不是唯一复现条件。
受控环境验证重复执行；跨平台/版本比较用事先声明的容差和姿势指标，不保证逐字一致。
重复 seed 与状态数、采样预算、汇总规则事先固定，不根据低分事后挑选。
已有输出拒绝覆盖或写新的不可变运行目录；续跑仅恢复明确未完成任务。

## 5. 回对接与 pose QC

由独立生成的初始配体构象开始；天然配体坐标仅用作位点/参照，不能作为容易恢复原姿势的捷径。
参照明确原子与键级、质子化/互变异构一致性、重原子与对称性映射；需要对齐时按受体对齐。
不将配体单独拟合到参照后把拟合 RMSD 称为口袋内姿势恢复。

至少报告 top1_heavy_atom_rmsd、best_sampled_heavy_atom_rmsd、k、参考结构、
映射/对齐方法、seed 与采样预算。2 Å 为项目预声明的常用判据；不能用 best-of-many 冒充 top-1。
QC 保存工具版本和解析后的配置、每姿势化学/几何/立体/碰撞检查；
未执行、解析失败、不适用和检查未通过分开，不以空检查集合产生“全通过”。
PoseBusters 模式/阈值以实际锁定版本为准；记录 SDF 与受体输入，不能只检查 PDBQT 文件存在。

回对接和 QC 失败写出诊断候选（原子映射、准备、受体、位点、采样、评分），不直接归因为盒子。
失败任务可以有诊断输出，但不能进入标为已校准的候选排名。
回对接仅检验该设置的姿势恢复；已知活性/非活性或匹配 decoy 基准另评估筛选区分能力。
小 demo 的单体系通过不升级成跨靶点验证。

## 6. 预测/同源结构后续规则

综合口袋局部 pLDDT、PAE、结构域/组装状态、位点与已知配体证据；
不得机械删掉低于 70 的残基以生成新口袋。高分局部区域也不保证侧链/口袋状态适合配体。
无天然参照记 redocking_not_applicable；若有相关实验结构可设计 cross/template-docking 控制，
但不能把转移的模板配体称为本受体原位回对接。
同源模型记录模板、序列映射、覆盖、插缺与质量指标；来源三分法不作普遍高/中可信度标签。

## 7. 比较与解释

同受体、准备、评分、搜索协议下作探索性比较；不同靶点不直接总排，分数不换算为实测亲和力。
不同微状态/受体构象的汇总策略和搜索预算先声明，避免“状态多所以更容易得到最低分”。
多 seed 的分数范围/姿势聚类描述搜索稳定性，不能当独立生物学重复或置信区间。
距离接触不等于相互作用能；pose QC 通过不等于实验结合或药效证据。

## 8. 验收、CI 与历史迁移

轻量 CI：合成输入的契约/身份、盒子几何、原子映射、日志解析、状态传播、拒绝覆盖和失败例。
可选集成：显式触发小型真实 Vina 任务，固定合法可获取的输入及二进制；
记录实际运行预算，不称 workflow_dispatch 为自动夜间调度。
历史盘点先检查 config、脚本、命令和日志；config 缺 seed 不足以证明运行缺 seed。
旧目录、二进制、配置和结果只读留存并记录哈希；先迁移一例再扩批。
历史再现比较与新增对照校准分开；不声称旧结果是独立验证。

## 9. 依据

[Vina FAQ](https://autodock-vina.readthedocs.io/en/latest/faq.html)；
[Meeko](https://meeko.readthedocs.io/en/develop/lig_prep_basic.html)；
[PoseBusters](https://github.com/maabuu/posebusters)；
[AlphaFold 局部置信度](https://www.ebi.ac.uk/training/online/courses/alphafold/inputs-and-outputs/evaluating-alphafolds-predicted-structures-using-confidence-scores/plddt-understanding-local-confidence/)。
