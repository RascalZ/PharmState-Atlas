# Lumen Atlas 研究目录

本地预览版本 `r1-table1-20261124-s6` 收录 11 项研究。内容为 2026-11-24 R3-S6 工作稿表 1 的研究登记、比较范围和公开来源索引，发布状态为 `local_preview`。网站通过专用 MySQL 只读账号查询本目录。目录载入时仅需本文件夹的冻结 JSON 和独立实例配置。

## 数据口径与出处

- `r1-table1-20261124-s6.json` 保存校验过的静态输入。稿件 SHA-256 为 `7939a45d4aad738696fbf4dae451e6b0a97cb1f8a1d5e7cf1f78813d33bd9bab`，表 1 数据为第 13–23 行，补充材料信息来自同一工作稿的第 5、7 行及相关队列段落。各记录的 `source_line` 指向稿件，每条 `source_url` 指向公共研究登记。源表的当前文件 SHA-256 为 `30f8b3821b955d18c2852c4714c3d4bd9306979ebfcf2b25ffc792d74e9f8d17`。
- 公开英文标题采用 2026-11-24 的 NCBI GEO 和 Zenodo 元数据。按 10 个确切 GSE 登记号查询 Entrez GDS，ESearch 找到 10 项，ESummary 返回同样 10 个登记号，物种均为 Homo sapiens。Krieger 的作者存档由 Zenodo 记录 5552404 核对。入口、原始查询字符串、检索日期和 DOI 见 JSON 的 `sources`。元数据核对采用项目 `database-lookup` 1.8。
- 登记供者、培养单位及各分析可评供者各有自己的分母。文中未明确登记单位数的 5 项在 SQL 保留 NULL。GSE120065 标注为 `hold`，其余 10 项标注 `scoped`，后者表示“按具体比较可评”。这些字段描述登记资格。图点、评分与患者级药效不在此目录。
- 癌种标签把 HCMI 胰腺腺癌相关子集归入“胰腺癌”，保留一例亚型未明确的说明。GSE214295 单列“胰胆管混合”。模型标签把悬浮类器官单列，GSE120065 按工作稿子集记录。样本量按研究内口径，跨研究供者去重需要另外的身份依据。

## SQL 存储与查询

`schema.sql` 定义 MySQL 8 InnoDB / utf8mb4 表。`catalog_release` 记录版本、稿件和输入校验值、核对日期及发布状态。`catalog_study` 的主键为 `(release_id,slug)`。同一版本内部研究编号和论文排序各自唯一。不同版本可保留同一研究编号、slug 和排序。应用所有详情、分页、筛选和聚合查询均应传入选定的 release_id。

`(release_id,paper_order)` 支持有序分页。癌种、模型、资格各自以 `(release_id,<分类字段>,paper_order)` 支持筛选后排序。研究编号可经 `(release_id,study_code)` 精确检索。中文标签和英文标题为展示/小规模关键词检索字段。一般子串搜索的性能需结合实际规模复测。

## 导入和验证

在本机 PowerShell 运行：

```powershell
& 'C:\Python314\python.exe' -B -X utf8 'F:\课题\类器官数据\01_分析型文章与PharmState Atlas\PharmState Atlas\catalog\import_catalog.py'
```

导入器使用 Python 3.14、PyMySQL 1.1.2 和独立实例的 writer 配置，固定连接 `127.0.0.1:3317/lumen_atlas`。可用 `--snapshot <文件路径>` 指定符合相同数据契约的新本地版本。导入按命名锁串行运行，建表与索引迁移可重试，入库数据和读回核对处于同一事务。每个版本绑定原始输入的 SHA-256。相同版本重复运行仍保留相同记录数及内容，修订快照使用独立版本号。

此前单版本实例自动执行 `migrations/001_release_scoped_keys.sql`，一次 ALTER TABLE 更新主键和索引，并对所有记录、全部字段做迁移前后等值核对。2026-11-24 在专用实例上核实了 11 条元数据完整保留，另用自动回滚的事务验证两个版本的相同 11 个研究身份可共存。

本地检查使用已建立的 reader TLS 连接，每项预热后读取 64 次。按 slug 查询、胰腺癌筛选加论文排序、目录第一页分别使用 PRIMARY、idx_cancer_order、uq_study_paper_order。11 条数据时，三项查询从 SQL 发出到客户端完整接收的 p95 分别约为 0.67、0.78、0.69 毫秒。线上规模、连接建立、API 序列化、浏览器加载和渲染需要分别测量。

元数据检索方法参考 Kassis、Agarwal、He、Patel 与 Brueckner（2026），[Scientific Agent Skills](https://arxiv.org/abs/2609.00065)。

