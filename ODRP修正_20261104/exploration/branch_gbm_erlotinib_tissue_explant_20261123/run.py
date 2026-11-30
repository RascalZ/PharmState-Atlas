"""Run this branch in a separate working and temporary directory."""
import argparse
import os
import subprocess
import sys

from prepare_inputs import OUT

RSCRIPT = "D:/Env/R-4.4.0/bin/Rscript.exe"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", nargs="?", default="all",
                        choices=("all","sources","replay","tissue","preflight","estimate","figures"))
    phase = parser.parse_args().phase
    temp = OUT/"cache/r_temp"
    temp.mkdir(exist_ok=True)
    env = dict(os.environ)
    for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
        env[name] = "1"
    locale = "Chinese (Simplified)_China.utf8"
    env.update(TMP=str(temp), TEMP=str(temp), TMPDIR=str(temp),
               MPLCONFIGDIR=str(OUT/"cache/mpl"), LC_ALL=locale, LANG=locale)
    py = [sys.executable, "-B", "-X", "utf8"]
    r = [RSCRIPT, "--vanilla", "fit_m1.R"]
    phases = [
        ("sources",[py+["prepare_inputs.py"],py+["extract_counts.py"]]),
        ("replay",[py+["score_signature.py","replay"],r+["replay"]]),
        ("tissue",[py+["score_signature.py","tissue"]]),
        ("preflight",[r+["preflight"]]),
        ("estimate",[r+["estimate"]]),
        ("figures",[py+["aggregate.py"],py+["plot_pair.py"]]),
    ]
    for name, commands in phases:
        if phase not in ("all",name):
            continue
        for command in commands:
            subprocess.run(command,check=True,cwd=OUT,env=env,creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS)


if __name__=="__main__":
    main()
