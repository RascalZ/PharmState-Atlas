# PharmState Atlas 本地 MySQL

网站查询使用 MySQL Community Server 8.0.36，实例固定监听 `127.0.0.1:3317`，数据库名为 `lumen_atlas`。服务使用自己的 datadir、配置、账号和进程。网站访客无需登录。Node 后端作为 `lumen_reader` 访问，研究目录的建表和导入由 `lumen_writer` 执行。

## 启动和状态

本机已安装 `C:\Program Files\MySQL\MySQL Server 8.0\bin\mysqld.exe`，Python 3.14 已安装 PyMySQL。在 PowerShell 中运行以下命令。启动脚本在后台启动本机用户拥有的服务进程，并在返回前读取实际端口、datadir 和实例 UUID。电脑重新启动后可再次执行 start。

```powershell
$manager = 'F:\课题\类器官数据\01_分析型文章与PharmState Atlas\PharmState Atlas\database\instance.py'
& 'C:\Python314\python.exe' -B -X utf8 $manager start
& 'C:\Python314\python.exe' -B -X utf8 $manager status
```

需要维护新实例时，在确认网站空闲后运行 stop。stop 会用专用账号核对数据目录，执行 MySQL 正常关停并等待 PID 文件消失。

```powershell
& 'C:\Python314\python.exe' -B -X utf8 $manager stop
```

在新机器上，先准备 MySQL Server 8.0 和具备 PyMySQL 的 Python，使用相应脚本路径执行 `init`。该动作在空目录建立系统表、专用数据库和账号。配置过的同一实例再次执行 init 时会核对身份。单机应用的数据库表及稿件元数据由网站附带的目录导入脚本维护。

## 数据和私密配置

所有运行文件均位于 `%LOCALAPPDATA%\LumenAtlas\mysql`。其中 `data` 保存 InnoDB 文件，`my.ini` 是实例配置，`mysql.log` 记录服务日志。此目录 ACL 只授权当前 Windows 用户与 SYSTEM。凭据保存在项目目录之外。

| 文件 | 使用者 | 范围 |
|---|---|---|
| `reader.json` | 网站服务端 | 仅新库 SELECT |
| `writer.json` | 数据导入程序 | 新库内建表、索引和数据维护 |
| `admin.json` | 本机实例管理程序 | 首次授权、正常关停和恢复 |

三个文件均使用 UTF-8 JSON。网站和导入程序使用对应的 host、port、user、password、database 字段。密码由系统密码学随机源生成。管理脚本使用独立实例生成的 CA 证书与 MySQL 建立 TLS 连接。数据恢复后可使用 `status` 对照备份记录中的实例 UUID，再核对表行数和来源版本。数据库端口仅供本机访问。

