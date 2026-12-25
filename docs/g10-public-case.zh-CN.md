# 公开 RA 案例的 G10 评审与审计

本次使用[公开数据包](../examples/demo/DATA-ACCESS.md)的 0.10 主分析和三条已冻结的结构记录。0.05 敏感性分析须单独建目录、提名和评审。以下命令从仓库根目录运行，使用当前开发版。数据包、冻结目录、决定和证据留在本地，勿提交。

## 从现有工作区继续

```powershell
$r = 'results/alpha1-20261224-v4'
$f = 'results/alpha1-20261224-v1/frozen'
```

v4 已完成 11 条排除评审，属于旧版只读快照。下方步骤仅适用于按文末说明另建的新目录，
请先将 $r 改为新路径，勿修改历史输入。旧受体检查和证据哈希不可复用。
5F19 的 EDO、AKR 受添加剂规则阻止，6YOJ 存在替代构象，7XJO 的 RYH 只是聚合物链的一部分。
有序列冲突的记录如需纳入，另填 JSON 中的 `sequence_conflict_assessment`，逐项说明对位点和构建体的影响。
排除时可删除未填写的该可选字段。不要将测试参数或合成记录作为研究者证据。

### 1. 候选对决定

在 `forms/pair_decisions.tsv` 按 `pair_id` 对照 `pairs/candidate_pairs.tsv`。保留整表哈希。研究者填写 decision、reason_codes、rules_version、reviewer 及适用的 disease_evidence_refs，可定位到数据包 inputs/ctd_ra_evidence.tsv 中的具体记录。排除或待审须有小写理由码，多项用英文分号连接。详见[决定契约 §2.3](docking.md)。请勿将空白行当作已审。

```powershell
uv run python scripts/g10_case.py review-pairs $r $f
```

该步调用 `rnp pairs review`。检查 pairs_review 下的 reviewed_pairs.tsv 和 pairs_review_audit.json。只有 included 候选进入请求草稿。无纳入时没有受体可评，不能凭空添加请求。

### 2. 指定受体和位点

编辑 `forms/receptor_requests.tsv`，保留两列绑定值。研究者选择 pdb_id、蛋白作者链 chain 和作者编号的 site_residues（分号分隔，允许插入码）。多链可复制行后分别填写，未请求的候选须从请求表移除并复核审计中的 unrequested_included_pairs。未声明位点不能支持后续纳入。

```powershell
uv run python scripts/g10_case.py check $r $f
```

该步调用 `rnp receptors check`。逐条对照 receptors 下的 receptor_records.jsonl、residue_map.tsv 和 receptors_audit.json。not_applicable 不得人工覆盖。位点改变须重新检查。

### 3. 受体决定和证据

实际表为 `forms/receptor_decisions.tsv`。每行已绑定候选、受体及两份检查快照。*.template.* 只供预览。决定及理由规则同上。纳入时按[契约 §3.3](docking.md)填写组装体、口袋、位点证据类型、对照实例和两项距离阈值（Å），后者由研究者确定。用配体 label 链指定对照，核实其为 native_reference 和 noncovalent_small_molecule。

在 `forms/evidence/<pair_id>_<receptor_id>.json` 保留预填的四项。其余八项 assembly_id、pocket_id、control_comp_id、control_label_asym_id、control_role、site_evidence_refs、local_quality_refs、control_rationale 与对应决定逐字相同。另写三段独立评估，分别说明位点依据、局部质量及局限、对照适用性与依据。使用可定位的来源，保存为 UTF-8 无 BOM。证据最终保存后计算哈希。

```powershell
Get-ChildItem "$r/forms/evidence" -Filter *.json | ForEach-Object {
    [pscustomobject]@{
        evidence_file = "evidence/$($_.Name)"
        evidence_sha256 = (Get-FileHash -LiteralPath $_.FullName -Algorithm SHA256).Hash.ToLowerInvariant()
    }
} | Format-List
```

将相应路径和哈希填入决定表。非纳入如无证据，两列均留空。不得用空模板冒充证据。

```powershell
uv run python scripts/g10_case.py review-receptors $r $f
# 仅在前一步完整成功后执行
uv run python scripts/g10_case.py verify $r $f
```

该步调用 `rnp receptors review`。复核 receptors_review 下的 reviewed_receptors.jsonl、receptors_review_audit.json 和 run_manifest.json。检查决定引用、证据输入、几何检查状态、遗漏残基和未评项。verify 重新验证冻结目录与各阶段 Manifest 的输入、检查 M1–M2 输出哈希，在临时目录重放最终评审并比较审计。哈希与重放一致仅说明记录可追溯，科学判断须另行复核。

每次只执行一个动作。退出 2 时按报错检查输入，退出 3 时检查漂移或 partial。明确 needs_review 或缺失决定可能生成 partial 输出。保留已生成结果，另建版本目录重新提名和制表，禁止改写已登记输入。脚本不启用 --allow-partial，也不评定 alpha.1。

## 从已有交集另起一版

按[公开复现指南](../examples/demo/DATA-ACCESS.md)校验数据包，使用含提交记录的结构登记、STP 和交集阶段。保留原配置及所有绝对路径。新建独立版本目录并设置 $r、$f、$config 和 $intersect 后运行以下命令。若配置不在 $r/run.yaml，后续每个脚本命令也传 --config $config。

```powershell
uv run rnp pairs nominate --config $config --intersect $intersect --out "$r/pairs"
uv run python scripts/g10_case.py prepare $r $f --config $config
```

prepare 只为 needs_review 生成候选决定草稿。后续模板由现有输入 Schema 生成，空值有意无法通过正式评审。
