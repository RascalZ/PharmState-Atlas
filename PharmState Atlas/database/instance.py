"""Manage the loopback-only MySQL instance used by Lumen Atlas on Windows."""
import argparse
import csv
import io
import json
import os
import secrets
import socket
import subprocess
import sys
import time
from pathlib import Path

import pymysql

PRIVATE = Path(os.environ["LOCALAPPDATA"]) / "LumenAtlas" / "mysql"
DATA = PRIVATE / "data"
CONFIG = PRIVATE / "my.ini"
INIT = PRIVATE / "first-start.sql"
BINARY = Path(os.environ["ProgramFiles"]) / "MySQL" / "MySQL Server 8.0" / "bin" / "mysqld.exe"
HOST, PORT, DB = "127.0.0.1", 3317, "lumen_atlas"


def private_config(role):
    return json.loads((PRIVATE / (role + ".json")).read_text(encoding="utf-8"))


def open_connection(role):
    config = private_config(role)
    if (config["host"], config["port"], config.get("database", DB)) != (HOST, PORT, DB):
        raise RuntimeError("Unexpected local connection parameters.")
    tls = {"ca": str(DATA / "ca.pem"), "check_hostname": False}
    return pymysql.connect(**config, ssl=tls, connect_timeout=2, read_timeout=4, autocommit=True)


def instance_identity(role="reader"):
    with open_connection(role) as conn, conn.cursor() as cur:
        cur.execute("SELECT @@global.datadir, @@port, @@server_uuid, VERSION()")
        data, port, uuid, version = cur.fetchone()
    if Path(data).resolve() != DATA.resolve() or port != PORT:
        raise RuntimeError("The listener does not match this instance.")
    return {"port": port, "server_uuid": uuid, "version": version, "datadir": str(DATA)}


def listening():
    with socket.socket() as probe:
        probe.settimeout(0.3)
        return probe.connect_ex((HOST, PORT)) == 0


def configure():
    PRIVATE.mkdir(parents=True, exist_ok=True)
    if any(PRIVATE.iterdir()):
        if not CONFIG.exists():
            raise RuntimeError("Existing runtime is incomplete. Inspect the private directory before continuing.")
        return
    owner_csv = subprocess.check_output(["whoami", "/user", "/fo", "csv", "/nh"])
    owner_sid = next(csv.reader(io.StringIO(owner_csv.decode("mbcs"))))[1]
    subprocess.run(["icacls", str(PRIVATE), "/inheritance:r", "/grant:r",
                    f"*{owner_sid}:(OI)(CI)F", "*S-1-5-18:(OI)(CI)F"], check=True,
                   stdout=subprocess.DEVNULL)
    for role, user in (("admin", "root"), ("writer", "lumen_writer"), ("reader", "lumen_reader")):
        auth = dict(host=HOST, port=PORT, user=user, password=secrets.token_hex(32))
        if role != "admin":
            auth["database"] = DB
        (PRIVATE / (role + ".json")).write_text(json.dumps(auth, indent=2), encoding="utf-8")
    (PRIVATE / "tmp").mkdir()
    options = "\n".join([
        "[mysqld]", f'basedir="{BINARY.parent.parent.as_posix()}"', f'datadir="{DATA.as_posix()}"',
        f'tmpdir="{(PRIVATE / "tmp").as_posix()}"', f'log-error="{(PRIVATE / "mysql.log").as_posix()}"',
        f'pid-file="{(PRIVATE / "mysql.pid").as_posix()}"', f"port={PORT}", f"bind-address={HOST}",
        "mysqlx=OFF", "named_pipe=OFF", "shared_memory=OFF", "local-infile=OFF", "secure-file-priv=NULL",
        "skip-log-bin", "character-set-server=utf8mb4", "collation-server=utf8mb4_0900_ai_ci",
        "innodb-buffer-pool-size=96M", "max-connections=60", "default-time-zone=+00:00", ""
    ])
    admin, reader, writer = (private_config(role)["password"] for role in ("admin", "reader", "writer"))
    # The server executes these locally before accepting the first client. All credentials are generated here.
    sql = [
        f"ALTER USER 'root'@'localhost' IDENTIFIED BY '{admin}';",
        f"CREATE DATABASE IF NOT EXISTS {DB} CHARACTER SET utf8mb4 COLLATE utf8mb4_0900_ai_ci;",
        f"CREATE USER IF NOT EXISTS 'lumen_reader'@'{HOST}' IDENTIFIED BY '{reader}';",
        f"CREATE USER IF NOT EXISTS 'lumen_writer'@'{HOST}' IDENTIFIED BY '{writer}';",
        f"GRANT SELECT ON {DB}.* TO 'lumen_reader'@'{HOST}';",
        f"GRANT SELECT, INSERT, UPDATE, DELETE, CREATE, ALTER, INDEX, REFERENCES, CREATE VIEW, SHOW VIEW "
        f"ON {DB}.* TO 'lumen_writer'@'{HOST}';",
    ]
    INIT.write_text("\n".join(sql) + "\n", encoding="utf-8")
    # Publish the server configuration only after the private bootstrap SQL is complete.
    CONFIG.write_text(options, encoding="utf-8")


def start(initialize=False):
    if initialize:
        if not BINARY.is_file():
            raise RuntimeError("MySQL Server 8.0 executable was not found.")
        if listening() and not CONFIG.exists():
            raise RuntimeError("Port 3317 is already in use.")
        configure()
    if not CONFIG.is_file():
        raise RuntimeError("Initialize the independent instance first.")
    if listening():
        identity = instance_identity()
        if INIT.is_file():
            # A previous invocation may have ended after the successful first start.
            instance_identity("admin")
            INIT.unlink()
        return identity
    if not (DATA / "mysql.ibd").is_file():
        if not initialize or not INIT.is_file() or (DATA.exists() and any(DATA.iterdir())):
            raise RuntimeError("Missing or incomplete MySQL data directory. Existing files were preserved.")
        subprocess.run([str(BINARY), f"--defaults-file={CONFIG}", "--initialize-insecure"], check=True)
    args = [str(BINARY), f"--defaults-file={CONFIG}"]
    if INIT.is_file():
        args.append(f"--init-file={INIT}")
    process = subprocess.Popen(args, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                               stderr=subprocess.DEVNULL, creationflags=subprocess.CREATE_NO_WINDOW)
    latest_error = None
    for _ in range(120):
        if process.poll() is not None:
            raise RuntimeError(f"MySQL exited during startup with code {process.returncode}. See {PRIVATE / 'mysql.log'}")
        try:
            identity = instance_identity()
            if INIT.is_file():
                instance_identity("admin")
                INIT.unlink()
            return identity
        except pymysql.MySQLError as exc:
            latest_error = exc.args[0]
            time.sleep(0.4)
    raise RuntimeError(f"MySQL readiness timed out (error code {latest_error}). Inspect the local instance log.")


def stop():
    if not CONFIG.exists():
        raise RuntimeError("Instance has not been initialized.")
    if not listening():
        return {"stopped": True, "port": PORT}
    instance_identity("admin")
    with open_connection("admin") as conn, conn.cursor() as cur:
        cur.execute("SHUTDOWN")
    for _ in range(100):
        if not listening() and not (PRIVATE / "mysql.pid").exists():
            return {"stopped": True, "port": PORT}
        time.sleep(0.2)
    raise RuntimeError("Timed out while waiting for MySQL to stop.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=("init", "start", "status", "stop"))
    action = ap.parse_args().action
    try:
        if action == "stop":
            answer = stop()
        elif action == "status":
            answer = instance_identity()
        else:
            answer = start(initialize=action == "init")
        print(json.dumps(answer, ensure_ascii=False))
    except pymysql.MySQLError as exc:
        sys.exit(f"Local MySQL connection failed (code {exc.args[0]}).")

