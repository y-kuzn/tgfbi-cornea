#!/usr/bin/env python3
"""Export variant-level logistic regression estimates for S2 Data."""
import argparse
import csv
import io
import runpy
import shutil
from contextlib import chdir, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


def estimates(source, model, fit):
    if not fit.mle_retvals["converged"]:
        raise RuntimeError(f"Fit did not converge: {model}")
    terms = ["intercept", *model.split(" + ")]
    for i, term in enumerate(terms):
        lo, hi = fit.conf_int()[i]
        yield dict(
            script=source, model=model, term=term,
            n=int(fit.nobs), n_amyloid=int(fit.model.endog.sum()),
            beta=fit.params[i], se=fit.bse[i], ci95_low=lo, ci95_high=hi,
            wald_z=fit.tvalues[i], p_wald=fit.pvalues[i],
            log_likelihood=fit.llf, null_log_likelihood=fit.llnull,
            mcfadden_r2=fit.prsquared,
        )


def collect():
    # Each script writes its usual tables in the temporary directory.
    for num, term, key in (
        (39, "conservation", "m_cons"),
        (41, "CamSol", None),
        (42, "mCSM_ddG", "m_ddg"),
        (43, "AlphaMissense", "m_am"),
        (40, "FAS1_4", "m_f4"),
        (16, "delta_hydrophobicity", None),
    ):
        path = next((ROOT / "scripts").glob(f"{num}_*.py"))
        with redirect_stdout(io.StringIO()):
            data = runpy.run_path(str(path))
        if num == 39:
            yield from estimates(path.name, "RSA", data["m_rsa"])
        if num == 16:
            yield from estimates(path.name, f"RSA + {term}", data["fit"])
        elif num == 41:
            for name, x in data["measures"].items():
                label = "CamSol_" + name.replace(" ", "_").replace("-", "_")
                fit = data["fit"]
                yield from estimates(path.name, label, fit([x]))
                yield from estimates(path.name, f"RSA + {label}", fit([data["rsa"], x]))
        else:
            yield from estimates(path.name, term, data[key])
            yield from estimates(path.name, f"RSA + {term}", data["m_both"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=Path("S2_Data.csv"))
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for folder in ("data", "scripts", "results"):
            (work / folder).mkdir()
        for name in ("results/figure_variants.csv", "data/alphamissense_Q15582.tsv",
                     "data/camsol_intrinsic_tgfbi.tsv", "data/mcsm_stability_5nv6.tsv"):
            shutil.copyfile(ROOT / name, work / name)
        with chdir(work / "scripts"):
            rows = list(collect())
    with args.output.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"models={len({r['model'] for r in rows})}  terms={len(rows)}  file={args.output}")


if __name__ == "__main__":
    main()
