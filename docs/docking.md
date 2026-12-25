# 候选对选择与最小对接闭环（设计契约）

截至 2026-12-25，M1–M2（候选对提名、评审与阶段审计，受体检查与 G10 受体评审）已随 v0.4.0-alpha.1 预发布，不含对接。
M2 首切片（`rnp.receptors`：受体记录与残基映射 Schema、UniProt–PDB 映射及构建体一致性检查库，见 3.1）和 M2.2 离线命令 `rnp receptors check`（见 3.2）已实现；M2.3.2 接入 `rnp receptors review`。当前检查规则为 `v0.4.0-receptor-check.3`，包含保守尾段恢复和构建体风险记录；旧规则检查目录不在原位重放，须重跑到新目录。`g10-local-3` 的证据追溯、序列冲突评估与局部几何契约见 3.3。M3–M6 仍在规划中；M3 的切片、验收标准与待研究者确认事项见[总规划](project-plan.zh-CN.md)第 7.3 节，尚未实现。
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
