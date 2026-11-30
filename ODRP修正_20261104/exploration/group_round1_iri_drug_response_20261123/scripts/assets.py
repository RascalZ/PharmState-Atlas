from common import *
from concurrent.futures import ThreadPoolExecutor
import io, zipfile

FILES = {
    "PMC10518256": [
        "43018_2023_628_MOESM2_ESM.xlsx",
        "43018_2023_628_MOESM8_ESM.xlsx",
        "43018_2023_628_MOESM18_ESM.xlsx",
    ],
    "PMC9817273": [
        "13046_2022_2591_MOESM1_ESM.xlsx",
        "13046_2022_2591_MOESM2_ESM.xlsx",
        "13046_2022_2591_MOESM10_ESM.docx",
    ],
    "PMC9631073": ["ADVS-9-2204097-s002.xls", "ADVS-9-2204097-s001.pdf"],
    "PMC13293968": ["mmc3.xlsx", "mmc6.xlsx", "mmc8.xlsx", "mmc11.xlsx"],
    "PMC8934649": ["gkab1201_supplemental_files.zip"],
}


def grab(x):
    p, name = x
    kind = name.split(".")[-1]
    kind = "zip" if kind == "docx" else kind
    a = fetch(p + "/" + name, S3 + "/" + p + ".1/" + name, kind, cap=95_000_000)
    if not a:
        raise RuntimeError((p, name))
    print(p, name, a.stat().st_size, flush=True)


def main():
    main_gate()
    with ThreadPoolExecutor(max_workers=3) as ex:
        list(ex.map(grab, [(p, n) for p, files in FILES.items() for n in files]))


if __name__ == "__main__":
    main()
