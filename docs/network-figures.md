# 网络图形初稿（RCy3 companion）

> 状态：设计 + adapter + 仓库内 companion skill；不是 `rnp` 核心能力，也不改变 CLI、wheel 或默认环境。
> 日期：2026-11-28。
> 相关：`rnp network` 的节点/边表、`skills/np-workflow/SKILL.md`、外部 `rcy3-network-drafts` skill。

## 1. 定位

`rnp network` 已经产出 Cytoscape 可读的节点表、边表和审计。图形层只做一件事：

```text
冻结的网络表 → 规范化 manifest → RCy3 渲染 → 可手调的 .cys / PNG / SVG
```

它不计算交集、不构造网络、不下载 STRING、不解释机制，也不把图上的 Degree 或边当作新的
实验证据。图是**表达层**；预测网络和功能关联仍按预测/关联描述。

**唯一事实来源与不可字节复现声明：**由适配器 CLI（`scripts/prepare_rcy3_manifest.py`）生成的
`manifest.tsv` 及规范化节点/边表是渲染层的**唯一事实来源**（确定性、同输入字节一致）。
经 Cytoscape/RCy3 渲染产出的图形文件（`.cys`、`.png`、`.svg`）**不可字节复现**：`.cys`
内含会话 SUID 与 ZIP 元数据，PNG/SVG 受 Cytoscape 版本、JVM 与系统字体栅格化/序列化影响。
`session_audit.tsv` 记录的 `.cys` SHA-256 仅证明当次渲染产物未被篡改，不代表跨次运行或跨环境
的字节一致。

刻意不把 RCy3 放进 `rnp` 核心，原因：

- RCy3 需要 R、Cytoscape 桌面会话和 CyREST，不是无 GUI 的确定性计算依赖；
- Cytoscape 样式/版本和 `.cys` 模板会漂移，不适合进入默认 CI；
- 核心包必须保持可离线复算；图形层可以单独失败、单独重跑。

## 2. 边界

### 本切片负责

- 把 `rnp network` 的 `nodes.tsv`、`edges.tsv`（及可选 `node_attributes.tsv`）转成
  `rcy3-network-drafts` 能读取的 manifest；
- 校验节点/边完整性、唯一疾病节点、化合物 MOL 编号和路径；
- 生成规范化表、manifest 和输入哈希审计；
- 支持一个独立的、已审计的 PPI 表作为可选输入（不由本 adapter 下载/构造）。

### 本切片不负责

- `rnp network` 之外的网络计算、交集、STRING 下载或拓扑算法重写（中心性/hub 排序 `rnp hubs compute`
  与模块分析 `rnp mcode` 维持后续独立扩展，不在此渲染层实现）；
- 在 Cytoscape 里调整样式、手工排版或生成投稿级图；
- 把 `.cys`、RCy3 或 Cytoscape 加入 `renv.lock`/默认 wheel；
- 把私有/旧项目的本地路径、未发表数据或参考 `.cys` 提交进仓库；
- 宣称 PPI 是物理相互作用，或宣称图证明机制/疗效。

## 3. 输入与输出

### 3.1 CTD 输入

每个组一个目录，通常来自：

```text
results/<run_id>/network/<group>/
├── nodes.tsv            # Node, Type, Label
├── edges.tsv            # Source, Target, Interaction
├── node_attributes.tsv  # Node, Type, MOLID（可选但推荐）
└── ...
```

要求：

| 文件 | 必需列 | 约束 |
|---|---|---|
| `nodes.tsv` | `Node`, `Type`, `Label` | `Node` 唯一；`Type` ∈ `Compound/Target/Disease`；恰好一个 `Disease` |
| `edges.tsv` | `Source`, `Target`, `Interaction` | 端点必须存在；不允许自环；不允许重复 `(Source, Target, Interaction)` |
| `node_attributes.tsv` | `Node`, `MOLID` | `Node` 必须存在；同一节点不得重复；`MOLID` 为空时回退到 `Label` |

`MOLID` 只作为显示缩写，不替代稳定的 `Node`/化合物身份。原始名称保留在 `name` 列。

### 3.2 PPI 输入（可选）

PPI 不是 `rnp network` 的产物；只有用户已有**同物种、同交集靶点、参数已审计**的 STRING 表时才提供。

| 文件 | 必需列 | 约束 |
|---|---|---|
| PPI 节点 | `id`, `name` | `id` 唯一；可带 `Degree`，若带则必须等于重算值 |
| PPI 边 | `source`, `target`, `interaction` | 无向边只保留一条；无自环；端点存在；可带 `combined_score` |

adapter 会按实际显示的无向边重算 Degree；不会把 STRING 的 `functional` 边改写成物理 PPI。

### 3.3 参考模板

`--reference-cys` 是用户提供的参考 Cytoscape 会话（例如用户自备的历史样式）。它必须是真实 `.cys`；
`--reference-view` 仅在参考会话有多个视图时填写 `views/` 下主网络 `.xgmml` 的文件名。
模板通常包含历史样式，**不随仓库或 wheel 分发**。

### 3.4 输出

```text
<out>/
├── manifest.tsv          # 9 列，含 type_map、cyrest_host、cyrest_port
├── manifest_audit.json   # 输入/模板哈希、行数、生成参数
└── tables/
    ├── <key>_nodes.tsv   # id, Type, Display_label, name, MOLID
    └── <key>_edges.tsv   # source, target, interaction
```

manifest 的路径使用相对 `<out>` 的 POSIX 形式；跨盘符时才使用绝对路径。该目录必须是新目录；
adapter 不做覆盖。

`type_map` 是显式的 `Type=shape,fill,width,height,font` 映射，多个 Type 用 `;` 分隔；renderer
只按这个映射设置样式，不再从参考会话的 `VEE/HEXAGON` 形状反推节点角色。`cyrest_host` 和
`cyrest_port` 由 manifest 提供，renderer 不再写死 `127.0.0.1:1234`。默认值见
`scripts/prepare_rcy3_manifest.py`，可用 `--type-map`、`--cyrest-host`、`--cyrest-port` 覆盖。

### 3.5 稳定映射

| 源 | manifest/规范化表 |
|---|---|
| `Node` | `id` |
| `Type` | `Type`（原样） |
| `Label` | `name`；靶点/疾病同时作为 `Display_label` |
| `MOLID` | 化合物 `Display_label` 优先使用；同时保留为 `MOLID` |
| `Source`/`Target`/`Interaction` | `source`/`target`/`interaction` |
| 组目录名 | `key`，只保留字母/数字/`_`/`-`；冲突时拒绝 |

`key` 在同一 manifest 内唯一；每个 CTD 组生成一行，PPI 可选一行，不混合多个同名组。

## 4. 边界与科学措辞

- CTD 图是**预测的成分–靶点–疾病关联**；边不是实验验证的通路。
- PPI 图是**功能关联**（STRING `functional`），不是物理相互作用；Degree 只描述当前显示边。
- `MOLID` 是显示缩写，不是新的化合物主键；`Node`/稳定 ID 仍是主键。
- 图中省略的节点、未映射基因和孤立节点必须在原始网络/PPI 记录中保留；不要为了图面整洁而删除。
- 参考 `.cys` 只影响样式和布局，不改变节点/边集合。

## 5. 验收

### A. adapter（可自动测试）

使用 `examples/network-figures/` 的合成 fixture：

- 5 个 CTD 节点、4 条边；恰好 1 个 `Disease`；
- 两个化合物分别得到 `MOL0001`、`MOL0002`；靶点和疾病回退到 `Label`；
- 输出 manifest 恰好 9 列，路径相对输出目录，`type_map` 明确列出 Compound/Target/Disease；
- 第二次运行到新目录得到相同 manifest 字节；
- 自定义 `--type-map`、`--cyrest-host`、`--cyrest-port` 能写入 manifest 和 `manifest_audit.json`；
- 缺端点、重复节点、缺疾病/多疾病、重复边、缺参考 `.cys` 时退出 2，且不留下输出目录；
- 可选 PPI fixture：3 个节点、2 条边，Degree 重算为 `2/1/1`。

CI 只跑 adapter/契约测试；不要求 Cytoscape。

### B. renderer（人工验收）

完整流程、命令、退出码和记录表见
[`docs/network-figures-acceptance.md`](network-figures-acceptance.md)。简要：

- 用 `skills/rcy3-network-drafts/scripts/preflight.R` 检查空白会话和版本；缺 Cytoscape/CyREST 时
  `preflight.R` 与 `render_drafts.R` 都会在创建输出目录前干净拒绝并明确报错（退出码 2），缺可选
  R 包时退出 5；
- 用 `scripts/check_rcy3_acceptance.py` 自动检查 `.cys`/PNG/SVG、audit 和输入哈希；
- 在 Cytoscape 中人工抽看形状/标签/布局，并记录 Cytoscape/RCy3/R 版本；
- 2026-11-28 已在 Cytoscape 3.10.5 空白会话中完成 CTD 的自动后检与人工抽看及 PPI 主网络的自动后检
  与 PNG 抽看，详见 `docs/network-figures-acceptance.md`（PPI `.cys` 逐项签字仍待办；技术验收不等于
  生物学验证，也不代表渲染图可字节复现）。
- 任何 `0xC0000005` 兼容性问题都要记录；失败不影响 adapter/CI，但不能宣称 renderer 已通过。

### C. 范围验收

- 不修改 `rnp` 的 CLI、`schemas/`、`pyproject.toml`、`uv.lock` 或 `renv.lock`；
- 不提交 `.cys` 二进制、旧项目模板或私有数据；
- 文档明确“预测/功能关联”，不写“机制验证”。

## 6. 文件与后续

当前切片：

- `scripts/prepare_rcy3_manifest.py`（manifest 含显式 `type_map` 和 CyREST 地址）
- `scripts/check_rcy3_acceptance.py`（renderer 输出的自动后检）
- `examples/network-figures/`（合成 fixture）
- `tests/unit/test_prepare_rcy3_manifest.py`
- `skills/rcy3-network-drafts/SKILL.md`、`skills/rcy3-network-drafts/scripts/render_drafts.R`
- `skills/rcy3-network-drafts/scripts/preflight.R`、`docs/network-figures-acceptance.md`

renderer 已完成代码适配：按 manifest 的 `Type`/`type_map` 设置形状、颜色、尺寸和字号，从
`cyrest_host`/`cyrest_port` 建立连接，不再从参考会话的 `VEE/HEXAGON` 反推角色。它仍需在
真实 Cytoscape + 参考 `.cys` 上按验收流程人工签字；未验收前不宣称已产出投稿级图。

后续与状态：

- `renv.rcy3.lock` 已生成（可选 RCy3 闭包；尚未在干净库中 restore 验证）
- 在一个真实 CTD + PPI 案例上完成验收后，再决定是否作为 v0.3.x 的独立图形交付 track 发布。
