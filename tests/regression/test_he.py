#!/usr/bin/env python3

import argparse
import math
from pathlib import Path

from gcta_runner import read_floats, run_gcta
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes


def solve_ols(grm_prefix, pheno_path, selected_ids=None):
    ids = [tuple(line.split()[:2]) for line in Path(f"{grm_prefix}.grm.id").read_text().splitlines()]
    phenotype_rows = [line.split() for line in Path(pheno_path).read_text().splitlines()]
    phenotype_by_id = {tuple(fields[:2]): float(fields[2]) for fields in phenotype_rows}
    if selected_ids is None:
        selected_ids = ids
        assert len(ids) == len(phenotype_rows)
    selected_set = set(selected_ids)
    selected = [index for index, sample in enumerate(ids) if sample in selected_set]
    assert len(selected) == len(selected_set)
    phenotypes = [phenotype_by_id[ids[index]] for index in selected]
    mean = sum(phenotypes) / len(phenotypes)
    scale = math.sqrt(sum((value - mean) ** 2 for value in phenotypes) / (len(phenotypes) - 1))
    values = [(value - mean) / scale for value in phenotypes]
    positions = {sample: position for position, sample in enumerate(selected)}
    grm = read_floats(Path(f"{grm_prefix}.grm.bin"))
    lhs00 = lhs01 = lhs11 = 0.0
    rhs_cp = [0.0, 0.0]
    rhs_sd = [0.0, 0.0]
    index = 0
    for row in range(len(ids)):
        for column in range(row + 1):
            relatedness = grm[index]
            index += 1
            if row == column or row not in positions or column not in positions:
                continue
            output_row = positions[row]
            output_column = positions[column]
            lhs00 += 1.0
            lhs01 += relatedness
            lhs11 += relatedness * relatedness
            cross_product = values[output_row] * values[output_column]
            squared_difference = (values[output_row] - values[output_column]) ** 2
            rhs_cp[0] += cross_product
            rhs_cp[1] += relatedness * cross_product
            rhs_sd[0] += squared_difference
            rhs_sd[1] += relatedness * squared_difference
    assert index == len(grm)
    lhs = [[lhs00, lhs01], [lhs01, lhs11]]
    determinant = lhs[0][0] * lhs[1][1] - lhs[0][1] ** 2
    inverse = [
        [lhs[1][1] / determinant, -lhs[0][1] / determinant],
        [-lhs[0][1] / determinant, lhs[0][0] / determinant],
    ]
    beta_cp = [
        inverse[0][0] * rhs_cp[0] + inverse[0][1] * rhs_cp[1],
        inverse[1][0] * rhs_cp[0] + inverse[1][1] * rhs_cp[1],
    ]
    beta_sd = [
        inverse[0][0] * rhs_sd[0] + inverse[0][1] * rhs_sd[1],
        inverse[1][0] * rhs_sd[0] + inverse[1][1] * rhs_sd[1],
    ]
    return beta_cp, beta_sd


def parse_output(path):
    sections = {}
    current = None
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line in ("HE-CP", "HE-SD"):
            current = line
            sections[current] = {}
        elif current and line.startswith("Intercept"):
            sections[current]["Intercept"] = float(line.split()[1])
        elif current and line.startswith("V(G)/Vp"):
            sections[current]["V(G)/Vp"] = float(line.split()[1])
    return sections


def main():
    parser = argparse.ArgumentParser(description="GCTA Haseman-Elston regression test")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", default="output", choices=("output",))
    args = parser.parse_args()
    markers, chromosomes = family_markers()
    prefix = Path(args.work) / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, _ = write_family_phenotypes(prefix, markers)
    grm = run_gcta(args.gcta, args.work, "grm", ["grm", "build", "--bfile", prefix])
    expected_cp, _ = solve_ols(grm, pheno)

    outputs = []
    for threads in (1, 4):
        output = run_gcta(
            args.gcta,
            Path(args.work) / f"threads_{threads}",
            "he",
            ["he", "univariate", "--grm", grm, "--pheno", pheno],
            threads=threads,
        )
        sections = parse_output(output.with_suffix(".HEreg"))
        assert math.isclose(sections["HE-CP"]["V(G)/Vp"], expected_cp[1], rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(sections["HE-CP"]["Intercept"], expected_cp[0], rel_tol=2e-5, abs_tol=1e-6)
        assert math.isfinite(sections["HE-SD"]["V(G)/Vp"])
        assert math.isfinite(sections["HE-SD"]["Intercept"])
        outputs.append(output.with_suffix(".HEreg"))
    assert outputs[0].read_bytes() == outputs[1].read_bytes()

    sample_ids = [tuple(line.split()[:2]) for line in Path(f"{grm}.grm.id").read_text().splitlines()]
    kept_ids = [sample for index, sample in enumerate(sample_ids) if index % 4 != 0]
    removed_id = kept_ids[2]
    keep = Path(args.work) / "input" / "he_keep.txt"
    keep.write_text("".join(f"{family}\t{individual}\n" for family, individual in reversed(kept_ids)), encoding="utf-8")
    remove = Path(args.work) / "input" / "he_remove.txt"
    remove.write_text(f"{removed_id[0]}\t{removed_id[1]}\n", encoding="utf-8")
    selected_ids = [sample for sample in kept_ids if sample != removed_id]
    expected_subset, _ = solve_ols(grm, pheno, selected_ids)

    subset_outputs = []
    for threads in (1, 4):
        output = run_gcta(
            args.gcta,
            Path(args.work) / "subset" / f"threads_{threads}",
            "he",
            ["he", "univariate", "--grm", grm, "--pheno", pheno, "--keep", keep, "--remove", remove],
            threads=threads,
        )
        result = output.with_suffix(".HEreg")
        sections = parse_output(result)
        assert math.isclose(sections["HE-CP"]["V(G)/Vp"], expected_subset[1], rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(sections["HE-CP"]["Intercept"], expected_subset[0], rel_tol=2e-5, abs_tol=1e-6)
        assert math.isfinite(sections["HE-SD"]["V(G)/Vp"])
        assert math.isfinite(sections["HE-SD"]["Intercept"])
        subset_outputs.append(result)
    assert subset_outputs[0].read_bytes() == subset_outputs[1].read_bytes()
    print("Passed HE independent OLS oracles, keep/remove selection and 1/4-thread agreement")


if __name__ == "__main__":
    main()
