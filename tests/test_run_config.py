import json

import pandas as pd
import pytest

import run_capsule
from cell_typing_table import build_cell_typing_table


def test_shipped_presets_are_valid():
    for path in sorted(run_capsule.CONFIG_DIR.glob("*.json")):
        run_capsule.resolve_settings({}, path.stem)


def test_explicit_args_override_preset_which_overrides_defaults():
    settings = run_capsule.resolve_settings(
        {"gmm_k": 8, "spots": None, "mouse_id": "839909"}, "p3_mixed_inhibitory_gmm"
    )
    assert settings["run_inhibitory_gmm"] is True
    assert settings["gmm_spots"] == "all_spots"
    assert settings["gmm_k"] == 8
    assert settings["spots"] == "filtered"
    assert settings["run_mapmycells"] is False


def test_unknown_preset_keys_and_bad_choices_are_rejected(tmp_path):
    bad_key = tmp_path / "bad_key.json"
    bad_key.write_text(json.dumps({"run_inhibitory_gmn": True}))
    with pytest.raises(ValueError, match="unknown keys"):
        run_capsule.resolve_settings({}, str(bad_key))
    with pytest.raises(ValueError, match="gmm_source"):
        run_capsule.resolve_settings({"gmm_source": "s3"}, None)
    with pytest.raises(FileNotFoundError):
        run_capsule.resolve_settings({}, "no_such_preset")


def test_cell_typing_table_includes_gmm_labels(tmp_path):
    folder = tmp_path / "inhibitory_gmm" / "inhibitory_cells_mixed_all_spots"
    folder.mkdir(parents=True)
    pd.DataFrame({"cell_id": [5, 9], "cluster": [3, 0]}).to_csv(
        folder / "mixed_cluster_labels_all_spots.csv", index=False
    )
    out = build_cell_typing_table(tmp_path, "839909", gmm_spots="all_spots")
    table = pd.read_csv(out)
    assert list(table.columns) == ["cell_id", "mouse_id", "kmean_cluster_2",
                                   "gmm_inhibitory_positive"]
    assert table.set_index("cell_id")["kmean_cluster_2"].to_dict() == {5: 3, 9: 0}
    assert build_cell_typing_table(tmp_path / "empty", "839909") is None

    subtypes = tmp_path / "inhibitory_gmm" / "subtypes"
    subtypes.mkdir()
    pd.DataFrame({"cell_id": [5, 9], "subclass": ["Vip", "Sst"], "subtype": ["Vip_Calb2", "Sst"],
                  "Vip": [300, 0]}).to_csv(subtypes / "cell_subtypes_clustering_genes.csv", index=False)
    table = pd.read_csv(build_cell_typing_table(tmp_path, "839909", gmm_spots="all_spots"))
    assert table.set_index("cell_id")["gmm_subtype"].to_dict() == {5: "Vip_Calb2", 9: "Sst"}


def test_cell_typing_table_covers_all_cells_when_classes_ran(tmp_path):
    folder = tmp_path / "inhibitory_gmm"
    folder.mkdir()
    pd.DataFrame({
        "cell_id": [5, 9, 11], "class": ["Inhibitory", "Excitatory", "Unassigned"],
        "slc17a7_positive": [True, True, False], "subclass": ["Vip", None, None],
        "subtype": ["Vip_Calb2", None, None], "subtype_silhouette": [0.41, None, None],
        "GFP": [1, 2, 3], "Slc17a7": [4, 300, 0],
    }).to_csv(folder / "cell_classes.csv", index=False)
    table = pd.read_csv(build_cell_typing_table(tmp_path, "839909", gmm_spots="all_spots"))
    assert len(table) == 3
    assert list(table.columns)[:8] == ["cell_id", "mouse_id", "class", "subclass", "subtype",
                                       "subtype_silhouette", "gmm_inhibitory_positive",
                                       "slc17a7_positive"]
    assert list(table.columns)[-2:] == ["GFP", "Slc17a7"]
    assert table["gmm_inhibitory_positive"].tolist() == [True, False, False]
    assert (tmp_path / "cell_typing_table.md").exists()


def test_spot_unmixing_mode_runs_the_gmm_first_on_its_source():
    settings = run_capsule.resolve_settings({}, "spot_unmixing")
    assert run_capsule.select_strategies(settings) == (True, True, True)
    settings = run_capsule.resolve_settings(
        {"spots": "spot_unmixing", "run_tasic_superclusters": True, "gmm_source": "pairwise"}, None)
    assert run_capsule.select_strategies(settings) == (False, True, True)
    assert settings["gmm_source"] == "spot_unmixing"
    settings = run_capsule.resolve_settings({"spots": "filtered"}, None)
    assert run_capsule.select_strategies(settings) == (True, False, False)


def test_mapmycells_reads_the_gmm_tables_in_spot_unmixing_mode(tmp_path):
    for which in ("inhibitory", "all_cells"):
        path = run_capsule.gmm_spot_unmixing_csv(tmp_path, which)
        path.parent.mkdir(parents=True)
        pd.DataFrame({"R1-488-GFP": [1]}, index=pd.Index([10], name="cell_id")).to_csv(path)
    _, inhibitory, all_cells = run_capsule.mapmycells_input_csvs(
        "790322", "spot_unmixing", tmp_path, data_root=tmp_path / "data")
    assert inhibitory == (tmp_path / "inhibitory_gmm" / "inhibitory_cells_unmixed_spot-unmixing"
                          / "unmixed_inhibitory_cells_spot-unmixing.csv")
    assert all_cells == (tmp_path / "inhibitory_gmm" / "all_cells_unmixed_spot-unmixing"
                         / "unmixed_all_cells_spot-unmixing.csv")
    # taxonomy_mapper takes the cell id from the first column whose name contains "cell_".
    assert pd.read_csv(all_cells).columns[0] == "cell_id"


def test_cell_typing_table_finds_spot_unmixing_gmm_labels(tmp_path):
    folder = tmp_path / "inhibitory_gmm" / "inhibitory_cells_unmixed_spot-unmixing"
    folder.mkdir(parents=True)
    (tmp_path / "inhibitory_gmm" / "inputs.json").write_text(json.dumps(
        {"table_type": "unmixed_spot-unmixing", "parameters": {"k": 20}}))
    pd.DataFrame({"cell_id": [5], "cluster": [3]}).to_csv(
        folder / "unmixed_cluster_labels_spot-unmixing.csv", index=False)
    table = pd.read_csv(build_cell_typing_table(tmp_path, "790322", gmm_spots="all_spots"))
    assert table.set_index("cell_id")["kmean_cluster_20"].to_dict() == {5: 3}


def test_asset_name_passes_the_spot_unmixing_project_prefix_on():
    aind_metadata = pytest.importorskip("aind_metadata")
    from datetime import datetime, timezone

    when = datetime(2026, 12, 10, 7, 0, 0, tzinfo=timezone.utc)
    assert aind_metadata.asset_name(["visual-learning_spot-unmixing_2026-12-10_06-00-00"], when) \
        == "visual-learning_cell-typing_2026-12-10_07-00-00"
