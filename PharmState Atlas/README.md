# PharmState Atlas

患者来源肿瘤模型的药物签名与体外反应证据库。打开[高级检索](http://127.0.0.1:4177/search)可从模型、签名成员、细胞状态或实测药敏进入记录。研究目录与检索来自独立 MySQL 实例 `lumen_atlas`。11 月 30 日新增的通路及同株药敏工具从经指纹核对的只读分析快照载入。

## 启动本地预览

在本项目目录使用 PowerShell 运行：

```powershell
& '.\Start-Preview.ps1'
```

脚本启动独立 MySQL 并验证目录，然后在后台运行已构建的网站。机器重启后可再次运行。同一地址已正常提供服务时脚本直接返回地址。预览仅监听本机，运行日志和服务 PID 在 `%LOCALAPPDATA%\LumenAtlas\preview`。

## 数据及用途

版本 `r1-table1-20261124-s6` 对应 2026 年 11 月 24 日工作稿 R1 表 1 及主图。目录保留登记供者、已知登记培养单位、实际比较范围、资格、稿件行号及作者存档网址。未确认的培养单位数使用 SQL NULL。主图来源表仅接入本机预览版本（local_preview）。

图 1A 的点表示供者，图 1B 的点表示真实签名或一套匹配基因表在该研究内的供者等权均值，图 1C 展示同一批核的 RNA 和 ATAC 两种单位。图 2 使用 159 基因完整版，分别列出高低组实际共低事件数和组内分母。每个面板保留源行号与完整图源文件的 SHA-256，前端可从图点或数据表选中观测。

`catalog/schema.sql` 定义 InnoDB / utf8mb4 的版本表和研究表。`catalog/r1-table1-20261124-s6.json` 是经核对的目录来源快照。导入工具在同一事务内写入并逐字段读回。网站运行时通过 MySQL 读取。代码目录、数据目录、端口、账号和凭据均由本项目独立管理。

## Web 与查询

React、TypeScript 和 Vite 实现页面，研究分布采用按需加载的 Apache ECharts，目录和证据表使用 TanStack Table。Browse 在浏览器内筛选 11 项研究。Search 按冻结版本从独立 MySQL 读取记录并在服务端建立只读检索索引，浏览器只接收当前页和各筛选项的命中数。

当前 7 项研究有逐行证据。747 条记录由 483 条图源比较、132 条 PDO 签名评分和 132 条体外测定组成。11 个来源签名中的 4,398 个不同基因符号可用于精确成员检索。基因条件仅命中具有已登记签名定义的评分。供者条件使用研究内编号，比较同一模型时可同时指定研究、供者及药物。[附加数据的来源与口径](evidence/README.md)

| 入口 | 用途 |
| --- | --- |
| `GET /api/catalog` | 当前预览版本的完整目录，按论文表序返回 |
| `GET /api/catalog/{slug}` | 按版本和稳定条目键查询单项研究 |
| `GET /api/health` | 验证服务与当前目录的可读性 |
| `/studies/{slug}` | 可收藏的研究详情地址 |
| `/studies/{slug}/donors/{donor}` | 研究内供者的药物、个体证据和图源记录 |
| `/drugs/{drug}`、`/signatures/{id}` | 药物覆盖及来源签名；签名上下调成员可检索、导出 |
| `/search` | 逐行检索，可组合研究、供者、药物、来源签名、基因成员、状态读出、测量方法等条件 |
| `GET /api/search` | 按条件返回记录、各筛选项的条数及分页信息，支持 `q`、`gene`、`type`、`study`、`drug`、`signature`、`source`、`state`、`donor`、`disease`、`model`、`method`、`status` |
| `GET /api/search.csv` | 导出所有匹配记录，保留数值、单位、状态、来源文件和行号 |
| `GET /api/evidence-sources` | 返回三份补充 CSV 与一份签名定义 JSON 的来源清单和记录数 |
| `/search/irinotecan`、`/search/oxaliplatin` | 药物交互分析，支持 `panel` 和 `study` 查询参数 |
| `/tools/pathways`、`GET /api/tools/pathways` | 两队列的 DNA 修复表达差、成员覆盖、可评及暂缓供者，以及 Krieger 的历史 Hallmark 富集。 |
| `/tools/paired-response`、`GET /api/tools/paired-response` | 研究内同株配对散点与可导出明细。按研究、药物、签名、读数和终点选择，保留测量方向、删失与可评范围。 |
| `/browse` | 研究、药物、签名和研究内供者目录，可按所属维度筛选 |
| `/statistics`、`GET /api/atlas` | 版本级覆盖矩阵、供者和证据分布及评分方法覆盖，支持下钻 |
| `GET /api/signatures/{id}` | 单条签名的原始编号、来源和成员方向 |
| `/download` | 研究目录、图源、评分、药敏、签名定义及全量证据，含各文件的字段字典 |
| `/methods`、`/about#citation` | 研究口径、数据版本和文本、BibTeX、RIS 引用 |
| `/api-docs`、`/openapi.json` | 只读接口、参数、调用示例及 OpenAPI 定义 |
| `/help` | 检索方法、指标与分母说明 |
| `GET /api/figures` | 当前版本各面板覆盖的研究 |
| `GET /api/figures/{panel}?study={slug}` | 按面板和可选研究读取 MySQL 中的图源记录及来源元数据 |
| `GET /api/figures/{panel}/source.csv` | 下载对应冻结图源的本地副本，提供前核对文件 SHA-256 |

服务验证目标数据库、端口、只读账号和独立数据目录。HTTP API 使用有界 MySQL 连接池和参数化查询，返回 `Server-Timing` 查询耗时、ETag 与压缩响应。带内容指纹的前端资源采用长期缓存。站点自托管脚本、字体回退和页面图像，读者点击出处链接时才访问外部存档。

## 重建与维护

数据库实例的管理方法见 [数据库说明](database/README.md)。在已有的独立实例中重新核查并导入当前目录：

```powershell
python -B .\catalog\import_catalog.py
python -B .\figures\import_figures.py
python -B .\evidence\import_evidence.py
```

服务启动后，运行 `python -B .\checks\verify_figure_api.py` 与 `python -B .\checks\verify_search_api.py` 可逐行比对冻结来源、网页检索和导出结果。[图源及口径](figures/README.md)

更新前端源代码后，构建生产静态文件：

```powershell
Push-Location .\web
npm.cmd ci
npm.cmd run build
Pop-Location
```

服务端依赖可在 `server` 目录用 `npm.cmd ci` 按锁文件恢复。重新构建后，运行 `.\Start-Preview.ps1 -Restart` 使新资源生效。脚本核实预览进程和端口归属后重启网站，MySQL 可继续提供查询。
