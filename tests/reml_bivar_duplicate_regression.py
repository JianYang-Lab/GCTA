#!/usr/bin/env python3
import argparse
import struct
import subprocess
import tempfile
from pathlib import Path

ERROR = "duplicate or conflicting phenotype records"


def write_fixture(root):
    ids = [(f"F{i // 4}", f"I{i}") for i in range(61)]
    prefix = root / "toy"
    with prefix.with_suffix(".grm.id").open("w") as stream:
        for family, individual in ids:
            stream.write(f"{family}\t{individual}\n")
    with prefix.with_suffix(".grm.bin").open("wb") as stream:
        for i in range(len(ids)):
            for j in range(i + 1):
                value = 1.0 if i == j else 0.01 + 0.001 * ((3 * i + 7 * j) % 5)
                stream.write(struct.pack("<f", value))

    records = []
    for i, (family, individual) in enumerate(ids):
        values = [str(0.1 * (i + trait) - 2.0) for trait in range(5)]
        records.append("\t".join((family, individual, *values)))
    records.append("\t".join((ids[0][0], ids[0][1], "9", "9", "9", "0.75", "-0.25")))
    phenotype = root / "duplicate.phen"
    phenotype.write_text("\n".join(records) + "\n")
    grm_list = root / "grms.txt"
    grm_list.write_text(f"{prefix}\n{prefix}\n")
    return prefix, phenotype, grm_list


def expect_rejection(gcta, root, label, grm_args, phenotype):
    output = root / label
    command = [
        str(gcta),
        "--reml-bivar",
        "4",
        "5",
        *grm_args,
        "--pheno",
        str(phenotype),
        "--out",
        str(output),
    ]
    result = subprocess.run(
        command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=30
    )
    if result.returncode == 1 and ERROR in result.stdout:
        return
    raise AssertionError(
        f"{label} returned {result.returncode}, expected exit 1 with {ERROR!r}\n"
        f"command: {' '.join(command)}\noutput:\n{result.stdout}"
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gcta", type=Path, default=Path("build/Release/gcta64"))
    args = parser.parse_args()
    gcta = args.gcta.resolve()
    with tempfile.TemporaryDirectory(prefix="gcta_bivar_duplicate_") as directory:
        root = Path(directory)
        prefix, phenotype, grm_list = write_fixture(root)
        expect_rejection(gcta, root, "single", ["--grm", str(prefix)], phenotype)
        expect_rejection(gcta, root, "multiple", ["--mgrm", str(grm_list)], phenotype)
    print("bivariate duplicate phenotype regression passed")


if __name__ == "__main__":
    main()
