import json

import pandas as pd
import pytest

from inhibitory_gmm.spot_tables import (
    build_cell_by_gene,
    discover_rounds,
    sort_columns_by_round_channel,
    spots_to_cell_by_gene,
)

GENES_R1 = {"405": "Rn28s", "488": "GFP", "561": "Slc17a7"}
GENES_R2 = {"488": "Calb2", "561": "Npy", "638": "Pvalb"}


def spots(rows):
    return pd.DataFrame(rows, columns=["spot_id", "chan", "cell_id", "chan_561_intensity"])


def write_processed(root, name, rnd, genes, frame, pkl_name=None):
    folder = root / name
    (folder / "image_spot_spectral_unmixing").mkdir(parents=True)
    manifest = {"round": rnd, "gene_dict": {c: {"gene": g} for c, g in genes.items()}}
    (folder / "processing_manifest.json").write_text(json.dumps(manifest))
    frame.to_pickle(folder / "image_spot_spectral_unmixing" / (pkl_name or f"mixed_spots_R{rnd}.pkl"))


def test_spots_to_cell_by_gene_maps_genes_and_applies_slc17a7_floor():
    frame = spots([
        (1, "488", 10, 0.0), (2, "488", 10, 0.0),
        (3, "561", 10, 250.0), (4, "561", 10, 150.0),  # second Slc17a7 spot is below the floor
        (5, "594", 11, 0.0),  # channel with no gene -> dropped
    ])
    long = spots_to_cell_by_gene(frame, "R1", GENES_R1, "839909", "all_spots")
    counts = dict(zip(long["round_chan_gene"], long["spot_count"]))
    assert counts == {"R1-488-GFP": 2, "R1-561-Slc17a7": 1}


def test_filtered_subset_needs_valid_spot_column():
    with pytest.raises(ValueError, match="valid_spot"):
        spots_to_cell_by_gene(spots([(1, "488", 10, 0.0)]), "R1", GENES_R1, "839909", "filtered")
    frame = spots([(1, "488", 10, 0.0), (2, "488", 10, 0.0)]).assign(valid_spot=[True, False])
    long = spots_to_cell_by_gene(frame, "R1", GENES_R1, "839909", "filtered")
    assert long["spot_count"].tolist() == [1]


def test_gene_deletions_follow_the_pairwise_capsule():
    frame = spots([(1, "488", 10, 0.0), (2, "561", 10, 300.0)])
    long = spots_to_cell_by_gene(frame, "R3", {"488": "Tac1", "561": "Gad2"}, "767022", "all_spots")
    assert long["gene"].tolist() == ["Gad2"]


def test_processed_rounds_use_manifest_round_and_stale_pickle_fallback(tmp_path):
    write_processed(tmp_path, "HCR_839909_2026-07-23_13-00-00_processed_2026-07-30_21-17-42", 1,
                    GENES_R1, spots([(1, "488", 10, 0.0)]))
    write_processed(tmp_path, "HCR_839909_2026-07-30_13-00-00_processed_2026-08-03_22-48-02", 2,
                    GENES_R2, spots([(1, "638", 10, 0.0)]), pkl_name="mixed_spots_R-1.pkl")
    write_processed(tmp_path, "HCR_111111_2026-07-30_13-00-00_processed_2026-08-03_22-48-02", 1,
                    GENES_R1, spots([(1, "488", 10, 0.0)]))
    kind, rounds = discover_rounds(tmp_path, "839909")
    assert kind == "processed"
    assert [(r.key, r.path.name) for r in rounds] == [("R1", "mixed_spots_R1.pkl"),
                                                      ("R2", "mixed_spots_R-1.pkl")]

    table = build_cell_by_gene(rounds, "839909", "all_spots")
    assert table.loc[10].to_dict() == {"R1-488-GFP": 1, "R2-638-Pvalb": 1}


def test_auto_prefers_the_pairwise_asset_and_reads_its_tables(tmp_path):
    write_processed(tmp_path, "HCR_837568-01_2026-07-23_13-00-00_processed_2026-07-30_21-17-42", 1,
                    GENES_R1, spots([(1, "488", 10, 0.0)]))
    round_dir = tmp_path / "837568-01_pairwise-unmixing_2026-07-22_00-00-01" / "837568-01_R1"
    round_dir.mkdir(parents=True)
    pd.DataFrame({"cell_id": [7, 7], "gene": ["GFP", "Slac17a7"],
                  "round_chan_gene": ["R1-488-GFP", "R1-561-Slac17a7"], "spot_count": [3, 4]}
                 ).to_csv(round_dir / "mixed_all_spots_cell_by_gene.csv", index=False)
    kind, rounds = discover_rounds(tmp_path, "837568-01", spots="all_spots")
    assert kind == "pairwise" and rounds[0].kind == "table"
    table = build_cell_by_gene(rounds, "837568-01", "all_spots")
    assert table.loc[7].to_dict() == {"R1-488-GFP": 3, "R1-561-Slc17a7": 4}

    kind, _ = discover_rounds(tmp_path, "837568-01", source="processed")
    assert kind == "processed"


def test_spot_parquet_asset_is_matched_by_subject(tmp_path):
    for subject in ("839909", "800995"):
        asset = tmp_path / f"cell-types-and-learning_spot-parquet_{subject}"
        asset.mkdir()
        (asset / "subject.json").write_text(json.dumps({"subject_id": subject}))
        (asset / "meta_R1.json").write_text(json.dumps({"round": 1, "key": "R1", "genes": GENES_R1}))
        spots([(1, "488", 10, 0.0)]).to_parquet(asset / "spots_R1.parquet")
    kind, rounds = discover_rounds(tmp_path, "839909")
    assert kind == "spot_parquet"
    assert [r.source_asset for r in rounds] == ["cell-types-and-learning_spot-parquet_839909"]
    table = build_cell_by_gene(rounds, "839909", "all_spots")
    assert table.loc[10].to_dict() == {"R1-488-GFP": 1}


@pytest.mark.parametrize("mouse", ["843000", "846289", "850399"])
def test_p3_hairpin_placeholders_resolve_to_the_panel(tmp_path, mouse):
    asset = tmp_path / f"openscope_spot-parquet_{mouse}"
    asset.mkdir()
    (asset / "subject.json").write_text(json.dumps({"subject_id": mouse}))
    (asset / "meta_R3.json").write_text(json.dumps(
        {"round": 3, "key": "R3", "genes": {"488": "B1", "561": "B3", "638": "B2"}}))
    spots([(1, "488", 10, 0.0), (2, "638", 10, 0.0)]).to_parquet(asset / "spots_R3.parquet")
    _, rounds = discover_rounds(tmp_path, mouse)
    table = build_cell_by_gene(rounds, mouse, "all_spots")
    assert table.loc[10].to_dict() == {"R3-488-Gad2": 1, "R3-638-Sst": 1}


def test_missing_inputs_raise(tmp_path):
    with pytest.raises(FileNotFoundError):
        discover_rounds(tmp_path, "839909")


def test_columns_sort_by_round_then_channel():
    cxg = pd.DataFrame(columns=["R2-488-Calb2", "R1-561-Slc17a7", "other", "R1-488-GFP"])
    assert list(sort_columns_by_round_channel(cxg).columns) == [
        "R1-488-GFP", "R1-561-Slc17a7", "R2-488-Calb2", "other"
    ]


def write_spot_unmixing(root, subject, wide, r1_spots=None,
                        name="visual-learning_spot-unmixing_2026-12-10_06-00-00"):
    asset = root / name
    (asset / "cell_by_gene").mkdir(parents=True)
    (asset / "data_description.json").write_text(json.dumps({"subject_id": subject}))
    wide.rename_axis("cell_id").astype("int32").to_parquet(asset / "cell_by_gene" / "cell_by_gene.parquet")
    if r1_spots is not None:
        (asset / "spots").mkdir()
        frame = pd.DataFrame(r1_spots, columns=["cell_id", "chan", "gene", "intensity",
                                                "valid_spot_bright"])
        frame = frame.astype({"cell_id": "int32", "chan": "category", "gene": "category",
                              "intensity": "float32"})
        frame.to_parquet(asset / "spots" / "unmixed_spots_R1.parquet")
    return asset


def test_spot_unmixing_is_preferred_and_recounts_slc17a7_with_the_floor(tmp_path):
    write_spot_unmixing(tmp_path, "790322", pd.DataFrame(
        {"R1-488-GFP": [9, 0, 5], "R1-561-Slc17a7": [3, 2, 1], "R5-594-Sst": [4, 1, 0]},
        index=[0, 10, 11]), r1_spots=[
            (10, "561", "Slc17a7", 250.0, True), (10, "561", "Slc17a7", 150.0, True),
            (10, "561", "Slc17a7", 900.0, True), (11, "561", "Slc17a7", 199.0, True),
            (0, "561", "Slc17a7", 900.0, True),   # outside cells
            (11, "488", "GFP", 900.0, True),      # other channel: counts unchanged
        ])
    write_spot_unmixing(tmp_path, "800995", pd.DataFrame({"R1-488-GFP": [1]}, index=[10]),
                        name="visual-learning_spot-unmixing_2026-12-11_06-00-00")
    round_dir = tmp_path / "790322_pairwise-unmixing_2026-07-22_00-00-01" / "790322_R1"
    round_dir.mkdir(parents=True)
    pd.DataFrame({"cell_id": [7], "gene": ["GFP"], "round_chan_gene": ["R1-488-GFP"],
                  "spot_count": [3]}).to_csv(round_dir / "mixed_all_spots_cell_by_gene.csv", index=False)

    kind, rounds = discover_rounds(tmp_path, "790322")
    assert kind == "spot_unmixing"
    assert [(r.key, r.kind, r.genes) for r in rounds] == [
        ("R1", "wide", {"488": "GFP", "561": "Slc17a7"}), ("R5", "wide", {"594": "Sst"})]
    assert {r.source_asset for r in rounds} == {"visual-learning_spot-unmixing_2026-12-10_06-00-00"}

    table = build_cell_by_gene(rounds, "790322", "filtered")
    assert table.index.name == "cell_id"
    assert table.to_dict(orient="index") == {
        10: {"R1-488-GFP": 0, "R1-561-Slc17a7": 2, "R5-594-Sst": 1},
        11: {"R1-488-GFP": 5, "R1-561-Slc17a7": 0, "R5-594-Sst": 0},
    }
    assert discover_rounds(tmp_path, "790322", source="pairwise")[0] == "pairwise"


def test_spot_unmixing_needs_the_spot_table_for_the_slc17a7_floor(tmp_path):
    write_spot_unmixing(tmp_path, "790322", pd.DataFrame({"R1-561-Slc17a7": [3]}, index=[10]))
    _, rounds = discover_rounds(tmp_path, "790322", source="spot_unmixing")
    with pytest.raises(FileNotFoundError, match="unmixed_spots_R1"):
        build_cell_by_gene(rounds, "790322", "all_spots")

def write_metrics(asset, version, floor_applied=True):
    (asset / "metrics.json").write_text(json.dumps(
        {"code_version": version, "rounds": {"R1": {"floor_applied": floor_applied}}}))


def test_spot_unmixing_from_026_uses_the_floored_r1_counts(tmp_path):
    """hcr-spot-unmixing >= 0.2.6 floors R1 itself: its main counts are used, no spot table needed;
    older assets (or a run with the floor off) still need the intensity recount."""
    wide = pd.DataFrame({"R1-488-GFP": [9, 0], "R1-561-Slc17a7": [3, 120]}, index=[10, 11])
    asset = write_spot_unmixing(tmp_path, "790322", wide)
    write_metrics(asset, "0.2.6")
    _, rounds = discover_rounds(tmp_path, "790322", source="spot_unmixing")
    table = build_cell_by_gene(rounds, "790322", "all_spots")
    assert table["R1-561-Slc17a7"].to_dict() == {10: 3, 11: 120}
    for version, applied in (("0.2.5", True), ("0.2.6", False)):
        write_metrics(asset, version, applied)
        with pytest.raises(FileNotFoundError, match="unmixed_spots_R1"):
            build_cell_by_gene(rounds, "790322", "all_spots")


def test_relative_slc17a7_cut_keeps_large_pvalb_cells():
    """Half the excitatory median: Pvalb-like cells with ~100 neighbour Slc17a7 spots are under
    it, excitatory cells are not."""
    import numpy as np

    from inhibitory_gmm.slc17a7 import relative_slc17a7_cut

    rng = np.random.default_rng(0)
    exc, inh, pvalb = rng.poisson(400, 5000), rng.poisson(10, 800), rng.poisson(100, 200)
    rel = relative_slc17a7_cut(np.r_[exc, inh, pvalb])
    assert 380 < rel["excitatory_median"] < 420 and rel["cut"] == 0.5 * rel["excitatory_median"]
    assert (pvalb <= rel["cut"]).mean() > 0.99 and (exc <= rel["cut"]).mean() < 0.01


def test_spot_unmixing_r1_uses_all_detections_from_the_long_table(tmp_path):
    """With the asset's long R1 table, GFP and Slc17a7 are every detection (not the floored main count, no recount)."""
    wide = pd.DataFrame({"R1-488-GFP": [9, 0], "R1-561-Slc17a7": [3, 120], "R5-594-Sst": [4, 1]}, index=[10, 11])
    asset = write_spot_unmixing(tmp_path, "790322", wide)
    write_metrics(asset, "0.2.5")
    pd.DataFrame({"cell_id": [10, 10, 11, 11], "chan": ["488", "561", "488", "561"],
                  "n_detected": [30, 8, 2, 300]}).to_parquet(asset / "cell_by_gene" / "cell_by_gene_R1.parquet")
    _, rounds = discover_rounds(tmp_path, "790322", source="spot_unmixing")
    table = build_cell_by_gene(rounds, "790322", "all_spots")
    assert table.to_dict(orient="index") == {
        10: {"R1-488-GFP": 30, "R1-561-Slc17a7": 8, "R5-594-Sst": 4},
        11: {"R1-488-GFP": 2, "R1-561-Slc17a7": 300, "R5-594-Sst": 1},
    }
