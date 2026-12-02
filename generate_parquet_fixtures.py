# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["h5py==3.16.0", "scipy==1.17.1", "numpy==2.3.5", "pandas==3.0.0", "pyarrow==23.0.1"]
# ///
"""Generate the Parquet fixtures used by scdownstream tests."""

import argparse
import io
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

FRAGMENTS = Path("intermediates/fragments")
DOUBLET_REGRESSIONS = Path("intermediates/doublet_detection/regressions")
CELL = "SRR28679756::CCTTTCTTCTGCTGCT"
SECOND_CELL = "SRR28679756::ATCATCTTCTGCTGTC"


def alignment_tables(root):
    with h5py.File(root / FRAGMENTS / "merged_outer.h5ad") as handle:
        index = pd.Index(handle["obs/_index"].asstr()[:], dtype=object)
        matrix = handle["X"]
        counts = csr_matrix(
            (matrix["data"][:], matrix["indices"][:], matrix["indptr"][:]),
            shape=tuple(matrix.attrs["shape"]),
        ).toarray()
    weights = np.arange(1, 9, dtype=np.float32)[None, :]
    vectors = (counts[:, :8].astype(np.float32) + weights) / (
        1.0 + counts[:, :8].sum(axis=1, keepdims=True)
    )
    categories = pd.Index(["0", "1"], dtype=object)
    return {
        "X_scvi": pd.DataFrame(vectors, index=index),
        "X_scvi-global_umap": pd.DataFrame(vectors[:12, :2], index=index[:12]),
        "scvi-global-1.0_leiden": pd.DataFrame(
            {
                "scvi-global-1.0_leiden": pd.Categorical(
                    ["0", "1"] * 6, categories=categories
                )
            },
            index=index[:12],
        ),
        "scvi-global-1.0_entropy": pd.DataFrame(
            {"scvi-global-1.0:entropy": np.linspace(0.0, 1.0, 12, dtype=np.float32)},
            index=index[:12],
        ),
    }


def fragment_regressions(root):
    literals = {
        "a_obs": f"cell,label,n_counts,score,flag,version.1\n{CELL},T_cell,100,1.0,True,first\n{SECOND_CELL},,,2.0,,\nnot_a_cell,ignored,999,9,True,ignored\n",
        "b_obs": f"cell,label,n_counts,score,flag,version.1\n{CELL},T_cell,100.0,1,True,first\n{SECOND_CELL},B_cell,,2,False,second\n",
        "a_var": "gene,selected,score\nFAM177A1P1,True,1.0\n",
        "b_var": "gene,selected,score\nFAM177A1P1,True,1\nPOMP,False,2.5\n",
        "a_conflict": f"cell,label\n{CELL},T_cell\n",
        "b_conflict": f"cell,label\n{CELL},B_cell\n",
        "annotations": f"cell,annotation:test:per_cell\n{CELL},T_cell\n{SECOND_CELL},T_cell\n",
        "missing_batch": f"cell,regression_batch\n{CELL},batch_a\n",
        "empty_batch": "cell,empty_batch\nnot_a_cell,\n",
    }
    tables = {
        name: pd.read_csv(io.StringIO(payload), index_col=0)
        for name, payload in literals.items()
    }

    cells = [f"cell_{i:03d}" for i in range(128)]
    tables["labels"] = pd.DataFrame(
        {
            "safe": [
                ("A B", "a_b", "T:CD4+", "B-cell.(naive)")[i % 4] for i in range(128)
            ],
            "collision": ["safe"] + ["A B" if i % 2 else "A_B" for i in range(1, 128)],
            "path": ["safe"] + ["bad/name"] * 127,
            "traversal": ["safe"] + [".."] * 127,
            "staged_input": ["labels" if i % 2 else "safe" for i in range(128)],
        },
        index=cells,
    )
    tables["panels"] = pd.DataFrame(
        {f"panel_{n}": [i < n for i in range(128)] for n in (1, 10, 19, 20, 32)},
        index=[f"GENE{i:03d}" for i in range(128)],
    )
    tables["previous_qc"] = pd.DataFrame(
        {"pct_counts_in_top_20_genes": 17.0}, index=cells
    )

    donor_rows = [
        (f"{donor}__{label}__{condition}", f"{donor}_{condition}")
        for donor in ("D01", "D02", "D03")
        for label in ("TypeA", "TypeB")
        for condition in ("Healthy", "Disease")
    ]
    tables["unpaired_obs"] = pd.DataFrame(
        {"unpaired_donor": [value for _, value in donor_rows]},
        index=[key for key, _ in donor_rows],
    )

    csv_cells = pd.read_csv(
        root / "pbmc/SRR28679756_filtered_matrix.csv", usecols=[0]
    ).iloc[:, 0]
    for name, batches in (
        ("interleaved", ["z_batch", "a_batch"] * 32),
        ("contiguous", ["z_batch"] * 32 + ["a_batch"] * 32),
    ):
        tables[name] = pd.DataFrame(
            {"regression_batch": batches}, index=csv_cells.tolist()
        )

    tables["large_integer"] = pd.DataFrame(
        {"large_integer": pd.array([9007199254740993, None], dtype="Int64")},
        index=[CELL, SECOND_CELL],
    )
    tables["uns_table"] = pd.DataFrame(
        {
            "source": ["sender", "receiver"],
            "target": ["receiver", "sender"],
            "ligand_complex": ["CXCL12", "CCL5"],
            "receptor_complex": ["CXCR4", "CCR5"],
            "magnitude_rank": [0.125, 0.5],
            "specificity_rank": [0.25, np.nan],
        },
        index=pd.Index([7, 3], dtype="int64"),
    )

    for slot, ids in (
        ("obs", [CELL, SECOND_CELL, "not_a_cell"]),
        ("var", ["FAM177A1P1", "POMP", "not_a_gene"]),
    ):
        tables[f"categorical_{slot}"] = pd.DataFrame(
            {
                "ordered_label": pd.Categorical(
                    ["high", None, "low"],
                    categories=pd.Index(
                        ["low", "medium", "high", "unused"], dtype=object
                    ),
                    ordered=True,
                ),
                "unordered_label": pd.Categorical(
                    ["B", "A", None],
                    categories=pd.Index(["B", "A", "unused"], dtype=object),
                ),
                "nullable_integer": pd.array([1, None, 3], dtype="Int64"),
                "nullable_boolean": pd.array([True, None, False], dtype="boolean"),
                "nullable_string": pd.array(["001", None, "NA"], dtype="string"),
                "nullable_float": [1.5, np.nan, 0.0],
            },
            index=ids,
        )
    return tables


def doublet_regressions():
    cells = [f"cell_{i:03d}" for i in range(128)]
    tables = {}

    def calls(name, positives, order=None, ids=None):
        order = list(range(127, -1, -1)) if order is None else order
        ids = cells if ids is None else ids
        tables[name] = pd.DataFrame(
            {"arbitrary_prefix": [i in positives for i in order]},
            index=[ids[i] for i in order],
        )

    calls("doubletdetection", {0, 1, 2})
    calls("scdblfinder", {1, 3})
    calls("scrublet", {0, 3})
    calls("solo", {4})
    calls("zero", set())
    tables["existing"] = pd.DataFrame({"solo_class": ["singlet"]}, index=cells[:1])
    tables["duplicate"] = pd.DataFrame(
        {"call": [True, False]}, index=[cells[0], cells[0]]
    )
    tables["missing"] = pd.DataFrame({"call": False}, index=cells[1:])
    tables["extra"] = pd.DataFrame({"call": False}, index=cells + ["cell_128"])
    tables["columns"] = pd.DataFrame({"call": False, "score": 9999}, index=cells)
    tables["null"] = pd.DataFrame(
        {"call": pd.array([False] * 128, dtype="boolean")}, index=cells
    )
    tables["null"].loc[cells[5], "call"] = pd.NA
    tables["invalid"] = pd.DataFrame(
        {"call": ["singlet" if i == 5 else "false" for i in range(128)]}, index=cells
    )
    tables["numeric"] = pd.DataFrame({"call": [i % 2 for i in range(128)]}, index=cells)

    order = list(range(64, 128)) + list(range(64))
    tables["doubletdetection_scores"] = pd.DataFrame(
        {"doubletdetection_score": [1000 + i for i in order]},
        index=[cells[i] for i in order],
    )
    tables["scdblfinder_scores"] = pd.DataFrame(
        {
            "scDblFinder.score": [2000 + i for i in order],
            "scDblFinder.class": [
                "doublet" if i in {1, 3} else "singlet" for i in order
            ],
            "scDblFinder.cxds_score": [i / 2 for i in order],
            "scDblFinder.mostLikelyOrigin": "A+B",
        },
        index=[cells[i] for i in order],
    )
    tables["scrublet_scores"] = pd.DataFrame(
        {"scrublet_score": [None if i == 2 else 3000 + i for i in order]},
        index=[cells[i] for i in order],
    )

    for sample, offset, sc_calls, scr_calls in (
        ("sample_a", 1000, {1, 2, 7}, {0, 2, 7}),
        ("sample_b", 2000, {4, 5, 10}, {3, 5, 10}),
    ):
        ids = [f"{sample}_{cell}" for cell in cells]
        calls(f"{sample}.scdblfinder", sc_calls, ids=ids)
        calls(
            f"{sample}.scrublet",
            scr_calls,
            list(range(1, 128, 2)) + list(range(0, 128, 2)),
            ids,
        )
        order = list(range(127, -1, -1))
        tables[f"{sample}.scores"] = pd.DataFrame(
            {
                "scDblFinder.score": [offset + i + 0.5 for i in order],
                "scDblFinder.class": [
                    "doublet" if i in sc_calls else "singlet" for i in order
                ],
                "scrublet_score": [offset + i + 0.25 for i in order],
            },
            index=list(reversed(ids)),
        )

    return tables


def parquet_bytes(frame):
    buffer = io.BytesIO()
    table = frame.rename_axis("__index__").reset_index()
    table.columns = table.columns.map(str)
    table.to_parquet(buffer, index=False, compression="snappy")
    return buffer.getvalue()


def doublet_bytes(frame):
    buffer = io.BytesIO()
    table = frame.copy()
    table.insert(0, "__index__", frame.index)
    table.to_parquet(buffer, index=False, compression="snappy")
    return buffer.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dataset-root", type=Path, default=Path(__file__).resolve().parent
    )
    parser.add_argument(
        "--check", action="store_true", help="Compare generated bytes with the fixtures"
    )
    args = parser.parse_args()
    groups = (
        (FRAGMENTS, alignment_tables(args.dataset_root), parquet_bytes),
        (
            FRAGMENTS / "regressions",
            fragment_regressions(args.dataset_root),
            parquet_bytes,
        ),
        (DOUBLET_REGRESSIONS, doublet_regressions(), doublet_bytes),
    )

    mismatches = []
    count = 0
    for directory, tables, encode in groups:
        for name, frame in tables.items():
            path = args.dataset_root / directory / f"{name}.parquet"
            payload = encode(frame)
            if args.check:
                if not path.is_file() or path.read_bytes() != payload:
                    mismatches.append(path)
            else:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(payload)
            count += 1
    if mismatches:
        parser.exit(
            1, "Missing or changed fixtures:\n" + "\n".join(map(str, mismatches)) + "\n"
        )
    print(f"{'Checked' if args.check else 'Wrote'} {count} Parquet fixtures")


if __name__ == "__main__":
    main()
