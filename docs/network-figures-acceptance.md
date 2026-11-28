# RCy3 网络图验收流程

> 状态：验收流程已建立；**真实 Cytoscape 渲染尚未在本机执行**。2026-11-28 的本机检查中，
> Cytoscape 是 3.10.4（不是验收目标 3.10.5），且当前会话有 2 个网络；`preflight.R` 因此按
> 设计退出 4。未完成第 8 节记录前，不得宣称已产出投稿级图，也不得把“代码测试通过”写成
> “Cytoscape 验收通过”。

相关：`docs/network-figures.md`、`scripts/prepare_rcy3_manifest.py`、
`scripts/check_rcy3_acceptance.py`、`skills/rcy3-network-drafts/`。

## 1. 目的与边界

这条流程只验收**表达层**：

```text
冻结网络表 → adapter manifest → RCy3 渲染 → .cys / PNG / SVG + audit → 自动检查 + 人工抽看
```

它不重新计算网络、不下载 STRING、不验证机制，也不把 Degree 或边当作实验证据。验收对象是
“文件齐、哈希对、样式/布局可复现、图能打开和手调”，不是“图在生物学上正确”。

## 2. 固定环境

| 组件 | 验收目标 | 说明 |
|---|---|---|
| R | 4.5.2 | `Rscript --version` |
| RCy3 | 2.32.0 | `packageVersion("RCy3")` |
| Cytoscape | 3.10.5 | 3.10.4 只算兼容性检查，不算正式验收 |
| CyREST | `127.0.0.1:1234`，或 manifest 指定端口 | 必须能访问 `/v1/version` |
| Python | 仓库 `uv` 环境 | adapter/checker 都用 `uv run` |
| 参考模板 | 真实 `.cys`，含一个主视图 | 不提交进 Git；放仓库外 |
| 可选环境锁 | `renv.rcy3.lock` | RCy3 2.32.0 + 44 个依赖记录；独立库，见第 10 节 |

`renv.rcy3.lock` 是**独立可选环境锁**，不替代本节的人工版本记录，也不进入默认
`renv.lock`/wheel/CI。它固定的是 R 4.5.2 + Bioconductor 3.23 的 RCy3 2.32.0 小环境；
核心 `renv.lock` 仍是 Bioconductor 3.22。

## 3. 前置条件

1. 仓库干净，记录 `git rev-parse HEAD`；验收期间不改代码。
2. **空白 Cytoscape 会话**：没有打开的 network、没有未保存的 session。
   - 不要为了验收直接关闭别人正在用的会话；保存后另开专用会话，或在另一台/另一个
     Cytoscape profile 上做。
   - `preflight.R` 检测到任何网络会退出 3，这是保护，不是脚本故障。
3. 已冻结的 `nodes.tsv`/`edges.tsv`（可选 `node_attributes.tsv`），以及同物种、同交集靶点、
   参数已审计的可选 PPI 表；不允许 adapter 现场下载。
4. 一个真实参考 `.cys`，且 `--reference-view` 能唯一确定主视图。
5. 输出目录必须是**新目录**；renderer 不做覆盖。

## 4. 自动前置检查

```powershell
Set-Location C:\DSH\reproducible-network-pharmacology
Rscript skills\rcy3-network-drafts\scripts\preflight.R 1234
```

预期最后一行：`PREFLIGHT_OK`。退出码：

| 码 | 含义 | 处理 |
|---|---|---|
| 0 | 空白会话，R/RCy3/Cytoscape 版本符合 | 继续 |
| 2 | 连不上 CyREST | 启动 Cytoscape/CyREST，确认端口 |
| 3 | 会话里还有网络 | 保存并换空白会话；不要删别人的网络 |
| 4 | R/RCy3/Cytoscape 版本不符合 | 记录实际版本；正式验收需 3.10.5/2.32.0/4.5.2 |
| 5 | 缺 R 包 | 按 `renv.rcy3.lock` 安装可选环境 |

## 5. 生成与渲染

### 5.1 adapter

合成 fixture 只用于 adapter 回归，不用于 renderer 验收。真实案例示例：

```powershell
uv run python scripts\prepare_rcy3_manifest.py `
  --network-dir results\<run_id>\network `
  --group <group> `
  --reference-cys D:\templates\reference.cys `
  --reference-view network.xgmml `
  --out results\<run_id>\figures_manifest
```

也可以把 `--group` 换成 `--network-dir results\<run_id>\network\<group>`；不要同时混用多个
同名组。若要加 PPI：

```powershell
uv run python scripts\prepare_rcy3_manifest.py `
  --network-dir results\<run_id>\network `
  --group <group> `
  --ppi-nodes D:\audited\ppi_nodes.tsv `
  --ppi-edges D:\audited\ppi_edges.tsv `
  --reference-cys D:\templates\reference.cys `
  --reference-view network.xgmml `
  --out results\<run_id>\figures_manifest
```

检查 `manifest.tsv` 恰好 9 列，`type_map` 覆盖 Compound/Target/Disease，`cyrest_host`/
`cyrest_port` 指向本次测试实例。

### 5.2 renderer

```powershell
$manifest = "results\<run_id>\figures_manifest\manifest.tsv"
$render = "results\<run_id>\figures_render"
Rscript skills\rcy3-network-drafts\scripts\render_drafts.R $manifest $render
```

renderer 会为每一行生成 `<key>_<kind>_draft.cys/.png/.svg`，以及
`session_audit.tsv`、`input_sha256.tsv`、`resolved_manifest.tsv`、`R_sessionInfo.txt`。
它会在写入前检查空白会话，绝不覆盖已有输出目录。

## 6. 自动后检

```powershell
uv run python scripts\check_rcy3_acceptance.py results\<run_id>\figures_render
```

通过时最后输出 `acceptance ok`。检查内容：

- manifest 9 列、每行 `type_map`/CyREST 地址合法；
- `session_audit.tsv` 与 manifest 行数一致，`Session/Style/Nodes/Edges` 匹配；
- `Reopened` 和 `Node_position_editable` 均为 `TRUE`；
- `.cys` 是含 XGMML 的 ZIP，PNG 是有效 PNG，SVG 是有效 `<svg>`；
- 审计 SHA-256 与 `.cys` 现文件一致，`input_sha256.tsv` 的输入哈希未变；
- 节点/边数和规范化表一致。

失败退出 2，且只报告问题，不修改输出。不要用“删掉重跑”掩盖哈希/数量不一致；先保留现场。

## 7. 人工抽看

自动检查不能判断图是否“能看”。在 Cytoscape 中打开每份 `.cys`，按下面清单签字：

- [ ] 文件能打开；只有一个主网络；无缺节点/缺边。
- [ ] Compound/Target/Disease 的形状、颜色、大小、字号符合 manifest 的 `type_map`；
      不再依赖参考会话的 `VEE/HEXAGON` 反推角色。
- [ ] 恰好一个 Disease 节点；化合物显示 MOLID 或明确回退标签；靶点标签不截断。
- [ ] 节点不重叠、不压边，疾病节点在画布内；缩放到 fit 后没有明显裁切。
- [ ] 打开 `.png`/`.svg`，确认与 `.cys` 的节点/边集合一致，文字可读。
- [ ] PPI（若有）标为“功能关联”，Degree 只描述当前显示边；没有写成物理 PPI。
- [ ] 关闭重开 `.cys`，移动一个节点后保存，审计仍能对应；不把手工调整后的图冒充自动结果。

## 8. 验收记录

把下面一行追加到本次验收记录（可放项目外部）：

```text
date | operator | commit | manifest_sha256 | Cytoscape | R | RCy3 | preflight | checker | manual | notes
```

只有同时满足以下条件才算通过：

1. `preflight.R` 退出 0；
2. `check_rcy3_acceptance.py` 退出 0；
3. 第 7 节人工清单全部勾选；
4. 输出目录、参考模板和版本均已记录；
5. 未修改 `rnp` CLI、`schemas/`、`pyproject.toml`、`uv.lock`、`renv.lock`。

任何一项失败：记录实际版本/退出码/截图，保留失败输出，不把状态改成“通过”。

## 9. 常见故障

| 现象 | 处理 |
|---|---|
| `PREFLIGHT_BLOCKED` + 3 个网络 | 保存工作，换空白会话；不要删别人的网络 |
| `PREFLIGHT_BLOCKED` + 版本不符 | 用 3.10.5 + RCy3 2.32.0 + R 4.5.2 重跑；3.10.4 只记兼容性 |
| `cannot reach CyREST` | 检查 Cytoscape 是否启动、Apps → CyREST 是否启用、端口是否被占用 |
| `Choose a new output directory` | 换新目录；不要覆盖上一次失败现场 |
| `0xC0000005` / Cytoscape 崩溃 | 记录版本和操作步骤；先试空白会话和更小网络，不宣称通过 |
| 哈希/计数不一致 | 保留输出，检查是否有旧文件混入；不要手工改 audit |
| PNG/SVG 为空或截断 | 检查 Cytoscape 窗口/导出错误；重跑仍失败则判失败 |

## 10. 与 `renv.rcy3.lock` 的关系

`renv.rcy3.lock` 是**独立可选环境锁**，只固定 RCy3 这一层；核心 `renv.lock` 不动，
默认 CLI/CI/wheel 也不读它。当前锁的记录：

| 项 | 记录 |
|---|---|
| R | 4.5.2 |
| Bioconductor | 3.23 |
| RCy3 | 2.32.0（44 个包记录的闭包） |
| 文件 | `renv.rcy3.lock`，89,820 bytes |
| 生成方式 | `renv::snapshot(packages = "RCy3", library = <系统 R 库>, force = TRUE)` |
| 状态 | 已生成、未在干净库中 restore 验证 |

它和核心锁的 Bioconductor 版本不同：核心 `renv.lock` 是 3.22，RCy3 2.32.0 属于 3.23。
这是有意分锁，不是把 3.23 混进默认环境。不要用 `renv::restore()` 不带 `lockfile` 去恢复
项目根目录，否则可能把核心环境也按 3.23 解析。

推荐在单独的 R 库中恢复，避免污染项目/系统库（PowerShell）：

```powershell
$env:R_LIBS = "C:\DSH\rnp-rcy3-lib"
New-Item -ItemType Directory -Force $env:R_LIBS | Out-Null
Rscript -e "renv::restore(lockfile = 'renv.rcy3.lock', library = Sys.getenv('R_LIBS'), prompt = FALSE)"
Rscript -e "library(RCy3); packageVersion('RCy3')"
```

恢复后再用同一个 `R_LIBS` 跑第 4 节 preflight。恢复失败、版本不符或缺少系统库时，
保留错误信息，**不要**把锁文件改成与实际环境不一致的版本；以验收记录为准并写明差异。
锁文件固定的是 R 包，不固定 Cytoscape/CyREST；后者仍由第 2、4 节单独检查。
