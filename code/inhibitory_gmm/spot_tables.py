"""Find a mouse's per-round spot tables under /data and build the all-rounds cell x gene.

Four input layouts are accepted, tried in this order when ``source="auto"``:

``spot_unmixing`` an hcr-spot-unmixing asset (per-spot NNLS). Its wide
                  ``cell_by_gene/cell_by_gene.parquet`` already holds the unmixed counts for
                  every round. From hcr-spot-unmixing 0.2.6 its R1 counts are brightness-floored
                  and used as-is; for older assets the Slc17a7 intensity floor is re-applied from
                  ``spots/unmixed_spots_R<N>.parquet``. These counts are unmixed, not mixed.
``pairwise``      a pairwise-unmixing asset. Each ``<mouse>_R<N>/`` folder already holds the
                  mixed cell-by-gene tables that capsule built (``mixed_filtered_*`` and
                  ``mixed_all_spots_*``), so they are read as-is.
``spot_parquet``  an hcr-cache-spot-table asset: ``spots_R<N>.parquet`` + ``meta_R<N>.json``.
``processed``     one processed HCR asset per round, each with ``processing_manifest.json``
                  and ``image_spot_spectral_unmixing/mixed_spots_R<N>.pkl``.

Spot-level sources are turned into counts with the same rules as the pairwise capsule
(gene deletions, per-gene intensity floors, optional ``valid_spot`` gate), so every source
yields the same ``R<N>-<channel>-<gene>`` labelled pivot.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

SOURCES = ("auto", "spot_unmixing", "pairwise", "spot_parquet", "processed")
SPOT_SUBSETS = ("filtered", "all_spots")

# Copied from hcr-pairwise-spot-unmixing so spot-level sources match its mixed tables.
SPOT_FILTER_GENES = {"Slc17a7": 200, "Slac17a7": 200}
GENE_DELETIONS = {"767022": {"R3": "Tac1"}, "755252": {"R3": "Tac1"}}
# P3 3-channel panel. Some P3 rounds record hairpin placeholders (B1, B2, ...) in their manifest
# gene_dict; the hairpin -> channel pattern matches this panel exactly (R1 B1/B2, R2 B2/B5/B1,
# R3 B1/B3/B2), as in hcr-data-packaging GENE_PANELS.json for 837568-02.
P3_PANEL = {
    "R1": {"488": "GFP", "561": "Slc17a7"},
    "R2": {"488": "Calb2", "561": "Npy", "638": "Pvalb"},
    "R3": {"488": "Gad2", "561": "Vip", "638": "Sst"},
}
GENE_DICT_OVERRIDES = {
    "767022": {"R4": {"488": "Tac1", "514": "Crh", "561": "Calb1", "594": "Calb2", "638": "Npy"}},
    **{m: P3_PANEL for m in ("843000", "842971", "853137", "846289", "850399")},
}
MOUSE_ID_ALIASES = {"767018": ["767108"]}
SPOT_UNMIXING_WIDE = Path("cell_by_gene") / "cell_by_gene.parquet"
# hcr-spot-unmixing applies its brightness floor to the passthrough R1 (GFP / Slc17a7) main
# counts from this version on, so those counts replace the intensity recount.
SPOT_UNMIXING_FLOORED_R1 = (0, 2, 6)

_ROUND_DIR = re.compile(r"_R(\d+)$")
_LABEL = re.compile(r"^R(\d+)-(\w+?)-(.+)$")


@dataclass
class RoundInput:
    round: int
    kind: str  # "table" (pre-built long cell-by-gene), "spots" or "wide" (spot-unmixing)
    path: Path
    source_asset: str
    genes: dict[str, str] = field(default_factory=dict)  # channel -> gene, spot sources only

    @property
    def key(self) -> str:
        return f"R{self.round}"


def _read_json(path: Path) -> dict:
    with open(path) as f:
        return json.load(f)


def _mouse_ids(mouse_id: str) -> list[str]:
    return [mouse_id, *MOUSE_ID_ALIASES.get(mouse_id, [])]


def _gene_map(mouse_id: str, round_key: str, genes: dict[str, str]) -> dict[str, str]:
    genes = {str(c): g for c, g in genes.items()}
    genes.update(GENE_DICT_OVERRIDES.get(mouse_id, {}).get(round_key, {}))
    return genes


def _subject_matches(asset: Path, mouse_id: str) -> bool:
    """True unless the asset's subject.json / data_description.json names another mouse."""
    record = next((p for p in (asset / "subject.json", asset / "data_description.json")
                   if p.exists()), None)
    return record is None or str(_read_json(record).get("subject_id")) in _mouse_ids(mouse_id)


def find_spot_unmixing_rounds(data_root: Path, mouse_id: str) -> list[RoundInput]:
    """Rounds in the mouse's hcr-spot-unmixing asset (all read from its one wide table)."""
    import polars as pl

    assets = [p for p in sorted(data_root.iterdir())
              if p.is_dir() and (p / SPOT_UNMIXING_WIDE).exists() and _subject_matches(p, mouse_id)]
    if not assets:
        return []
    if len(assets) > 1:
        print(f"  WARNING: {len(assets)} spot-unmixing assets for {mouse_id}; using {assets[-1].name}")
    asset = assets[-1]
    wide = asset / SPOT_UNMIXING_WIDE
    by_round: dict[int, dict[str, str]] = {}
    for column in pl.read_parquet_schema(wide):
        match = _LABEL.match(column)
        if match:
            by_round.setdefault(int(match.group(1)), {})[match.group(2)] = match.group(3)
    return [RoundInput(n, "wide", wide, asset.name, _gene_map(mouse_id, f"R{n}", genes))
            for n, genes in sorted(by_round.items())]


def find_pairwise_rounds(data_root: Path, mouse_id: str, spots: str) -> list[RoundInput]:
    assets = sorted(
        p for m in _mouse_ids(mouse_id) for p in data_root.glob(f"*{m}*_pairwise-unmixing*")
        if p.is_dir()
    )
    if not assets:
        return []
    asset = assets[-1]
    root = asset / "pairwise_unmixing" if (asset / "pairwise_unmixing").is_dir() else asset
    rounds = []
    for folder in sorted(p for p in root.iterdir() if p.is_dir()):
        match = _ROUND_DIR.search(folder.name)
        table = folder / f"mixed_{spots}_cell_by_gene.csv"
        if match and table.exists():
            rounds.append(RoundInput(int(match.group(1)), "table", table, asset.name))
    return sorted(rounds, key=lambda r: r.round)


def find_spot_parquet_rounds(data_root: Path, mouse_id: str) -> list[RoundInput]:
    rounds = []
    for asset in sorted(p for p in data_root.iterdir() if p.is_dir()):
        metas = sorted(asset.glob("meta_R*.json"))
        if not metas:
            continue
        # The asset name does not carry the mouse; subject.json (or data_description) does.
        if not _subject_matches(asset, mouse_id):
            continue
        for meta_path in metas:
            meta = _read_json(meta_path)
            parquet = asset / f"spots_{meta['key']}.parquet"
            if parquet.exists():
                rounds.append(RoundInput(int(meta["round"]), "spots", parquet, asset.name,
                                         _gene_map(mouse_id, meta["key"], meta.get("genes", {}))))
    return sorted(rounds, key=lambda r: r.round)


def find_processed_rounds(data_root: Path, mouse_id: str) -> list[RoundInput]:
    by_round: dict[int, RoundInput] = {}
    folders = sorted(
        p for m in _mouse_ids(mouse_id) for p in data_root.glob(f"HCR_{m}*_processed_*") if p.is_dir()
    )
    for folder in folders:
        manifest_path = next((p for p in (folder / "processing_manifest.json",
                                          folder / "derived" / "processing_manifest.json")
                              if p.exists()), None)
        if manifest_path is None:
            continue
        manifest = _read_json(manifest_path)
        if manifest.get("round") is None:
            continue
        n = int(manifest["round"])
        spots_dir = folder / "image_spot_spectral_unmixing"
        # Some datasets only have the stale R-1 name; the round always comes from the manifest.
        pkl = next((p for p in (spots_dir / f"mixed_spots_R{n}.pkl",
                                spots_dir / "mixed_spots_R-1.pkl") if p.exists()), None)
        if pkl is None:
            print(f"  {folder.name}: no mixed spot table, skipping")
            continue
        genes = {c: (v or {}).get("gene") for c, v in (manifest.get("gene_dict") or {}).items()}
        # Folders are name-sorted, so a later reprocess of the same round wins.
        by_round[n] = RoundInput(n, "spots", pkl, folder.name, _gene_map(mouse_id, f"R{n}", genes))
    return [by_round[n] for n in sorted(by_round)]


def discover_rounds(data_root: Path, mouse_id: str, spots: str = "all_spots",
                    source: str = "auto") -> tuple[str, list[RoundInput]]:
    """Return the source kind used and its rounds, trying each layout in order for ``auto``."""

    finders = {
        "spot_unmixing": lambda: find_spot_unmixing_rounds(data_root, mouse_id),
        "pairwise": lambda: find_pairwise_rounds(data_root, mouse_id, spots),
        "spot_parquet": lambda: find_spot_parquet_rounds(data_root, mouse_id),
        "processed": lambda: find_processed_rounds(data_root, mouse_id),
    }
    for kind in (finders if source == "auto" else [source]):
        rounds = finders[kind]()
        if rounds:
            return kind, rounds
    raise FileNotFoundError(
        f"No spot tables for mouse {mouse_id!r} (source={source!r}, spots={spots!r}) "
        f"under {data_root}"
    )


def _needed_columns(genes: dict[str, str]) -> list[str]:
    floors = [f"chan_{c}_intensity" for c, g in genes.items() if g in SPOT_FILTER_GENES]
    return ["chan", "cell_id", "valid_spot", *floors]


def _load_spots(path: Path, genes: dict[str, str]) -> pd.DataFrame:
    """Only the columns the counts need, with ``chan`` as a string categorical."""
    wanted = _needed_columns(genes)
    if path.suffix == ".parquet":
        import polars as pl

        frame = pl.read_parquet(path, columns=[c for c in wanted
                                               if c in pl.read_parquet_schema(path)])
        columns = {}
        for name in frame.columns:
            series = frame[name]
            if series.dtype == pl.Categorical:
                # Codes + categories avoid one Python string per spot.
                columns[name] = pd.Categorical.from_codes(
                    series.to_physical().to_numpy().astype("int32"),
                    categories=series.cat.get_categories().to_list(),
                )
            else:
                columns[name] = series.to_numpy()
        spots = pd.DataFrame(columns)
    else:
        spots = pd.read_pickle(path)
        spots = spots[[c for c in wanted if c in spots.columns]]
    spots["chan"] = spots["chan"].astype(str).astype("category")
    return spots


def spots_to_cell_by_gene(spots_df: pd.DataFrame, round_key: str, genes: dict[str, str],
                          mouse_id: str, spots: str) -> pd.DataFrame:
    """Long cell-by-gene (cell_id, gene, round_chan_gene, spot_count) from one round's spots."""

    if spots == "filtered":
        if "valid_spot" not in spots_df.columns:
            raise ValueError(
                f"{round_key}: spots='filtered' needs the valid_spot QC column, which only the "
                "pairwise-unmixing asset provides; use spots='all_spots' for this source."
            )
        spots_df = spots_df.loc[spots_df["valid_spot"].astype(bool)]
    chan = spots_df["chan"]
    if not isinstance(chan.dtype, pd.CategoricalDtype):
        chan = chan.astype(str).astype("category")
    chan = chan.cat.rename_categories(lambda c: str(c))
    spots_df = spots_df.assign(gene=chan.map(genes))
    spots_df = spots_df.dropna(subset=["gene"])

    deleted = GENE_DELETIONS.get(mouse_id, {}).get(round_key)
    if deleted:
        spots_df = spots_df.loc[spots_df["gene"] != deleted]

    channel_of = {g: c for c, g in genes.items() if g}
    for gene, floor in SPOT_FILTER_GENES.items():
        column = f"chan_{channel_of.get(gene)}_intensity"
        if gene in channel_of and column in spots_df.columns:
            spots_df = spots_df.loc[~((spots_df["gene"] == gene) & (spots_df[column] < floor))]

    counts = (
        spots_df.groupby(["cell_id", "gene"], observed=True)
        .size()
        .rename("spot_count")
        .reset_index()
    )
    counts["gene"] = counts["gene"].astype(str)
    counts.insert(2, "round_chan_gene",
                  round_key + "-" + counts["gene"].map(channel_of) + "-" + counts["gene"])
    return counts


def _recount_floored_gene(spots_path: Path, chan: str, floor: float) -> pd.Series:
    """Per-cell count of one channel's spots at or above *floor* (detected-channel intensity)."""
    import polars as pl

    if not spots_path.exists():
        raise FileNotFoundError(f"Spot table needed for the intensity floor is missing: {spots_path}")
    schema = pl.read_parquet_schema(spots_path)
    query = pl.scan_parquet(spots_path).filter(
        (pl.col("cell_id") > 0) & (pl.col("chan").cast(pl.Utf8) == chan)
        & (pl.col("intensity") >= floor)
    )
    if "valid_spot_bright" in schema:  # the main unmixed flag; all True in passthrough rounds
        query = query.filter(pl.col("valid_spot_bright"))
    counts = query.group_by("cell_id").agg(pl.len().alias("n")).collect()
    return pd.Series(counts["n"].to_numpy(), index=counts["cell_id"].to_numpy(), name="n")


def spot_unmixing_floors_r1(asset: Path) -> bool:
    """True when the asset's R1 main counts are brightness-floored (hcr-spot-unmixing >= 0.2.6,
    run without ``--no-passthrough-floor``), read from its ``metrics.json``."""
    path = asset / "metrics.json"
    if not path.exists():
        return False
    metrics = _read_json(path)
    try:
        version = tuple(int(p) for p in str(metrics.get("code_version", "")).split(".")[:3])
    except ValueError:
        return False
    if version < SPOT_UNMIXING_FLOORED_R1:
        return False
    return bool((metrics.get("rounds") or {}).get("R1", {}).get("floor_applied", True))


def build_spot_unmixing_cell_by_gene(rounds: list[RoundInput], mouse_id: str) -> pd.DataFrame:
    """All-rounds pivot from an hcr-spot-unmixing asset's wide unmixed table.

    Keeps the asset's main unmixed counts and applies the gene overrides / deletions. For assets
    before hcr-spot-unmixing 0.2.6, whose R1 counts are every detection, every SPOT_FILTER_GENES
    gene (Slc17a7) is recounted from that round's per-spot table with the same intensity floor as
    the mixed sources; from 0.2.6 the asset's brightness-floored main count is used as-is.
    """
    import polars as pl

    wide_path = rounds[0].path
    asset = wide_path.parent.parent
    floored = spot_unmixing_floors_r1(asset)
    by_key = {r.key: r for r in rounds}
    schema = pl.read_parquet_schema(wide_path)
    id_column = "cell_id" if "cell_id" in schema else "__index_level_0__"
    labels = [c for c in schema if (m := _LABEL.match(c)) and f"R{m.group(1)}" in by_key]
    print(f"  [spot_unmixing] {wide_path} ({len(labels)} columns)")
    frame = pl.read_parquet(wide_path, columns=[id_column, *labels])
    table = pd.DataFrame({c: frame[c].to_numpy() for c in labels},
                         index=pd.Index(frame[id_column].to_numpy(), name="cell_id"))
    table = table.loc[table.index > 0]

    renamed, dropped = {}, []
    for column in labels:
        round_num, chan, gene = _LABEL.match(column).groups()
        key = f"R{round_num}"
        gene = by_key[key].genes.get(chan, gene)
        if GENE_DELETIONS.get(mouse_id, {}).get(key) == gene:
            dropped.append(column)
        renamed[column] = f"{key}-{chan}-{gene}"
    table = table.drop(columns=dropped).rename(columns=renamed)

    # R1 (GFP / Slc17a7) is the inhibitory gate: when the asset has its long R1 table, use every detection. From
    # hcr-spot-unmixing 0.2.6 the R1 main counts are brightness-floored, which drops ~25 % of the GFP spots of Pvalb /
    # Sst cells; the GFP:Slc17a7 ratio gate is defined on detections.
    long_r1 = asset / "cell_by_gene" / "cell_by_gene_R1.parquet"
    r1_detected = "R1" in by_key and long_r1.exists()
    for column in list(table.columns):
        round_num, chan, gene = _LABEL.match(column).groups()
        floor = SPOT_FILTER_GENES.get(gene)
        if floor is None or (r1_detected and round_num == "1"):
            continue
        if floored:
            print(f"  {column}: the asset's brightness-floored main count "
                  f"({int(table[column].sum()):,} spots; no intensity recount)")
            continue
        counts = _recount_floored_gene(asset / "spots" / f"unmixed_spots_R{round_num}.parquet",
                                       chan, floor)
        extra = counts.index.difference(table.index)
        if len(extra):
            print(f"  WARNING: {len(extra):,} cells with {gene} spots are not in the wide table")
            table = table.reindex(table.index.union(counts.index), fill_value=0)
        before = int(table[column].sum())
        table[column] = counts.reindex(table.index, fill_value=0).to_numpy()
        print(f"  {column}: spots with intensity >= {floor}: {int(table[column].sum()):,} "
              f"of {before:,}")
    if r1_detected:
        lt = pd.read_parquet(long_r1, columns=["cell_id", "chan", "n_detected"])
        lt = lt[lt.cell_id > 0]
        lt["chan"] = lt["chan"].astype(str)
        for column in [c for c in table.columns if c.startswith("R1-")]:
            chan = _LABEL.match(column).group(2)
            n = lt[lt.chan == chan].groupby("cell_id")["n_detected"].sum()
            table[column] = n.reindex(table.index, fill_value=0).to_numpy()
            print(f"  {column}: all detections ({int(table[column].sum()):,} spots)")
    table = sort_columns_by_round_channel(table.sort_index().astype(int))
    table.index.name = "cell_id"
    return table.rename(columns=lambda c: c.replace("Slac17a7", "Slc17a7"))


def build_cell_by_gene(rounds: list[RoundInput], mouse_id: str, spots: str) -> pd.DataFrame:
    """All-rounds pivot: one row per cell, one ``R<N>-<channel>-<gene>`` column per gene."""

    if rounds and all(r.kind == "wide" for r in rounds):
        return build_spot_unmixing_cell_by_gene(rounds, mouse_id)
    pivots = []
    for r in rounds:
        print(f"  [{r.key}] {r.kind}: {r.path}")
        if r.kind == "table":
            long = pd.read_csv(r.path)
        else:
            long = spots_to_cell_by_gene(_load_spots(r.path, r.genes), r.key, r.genes, mouse_id, spots)
        pivots.append(long.pivot_table(index="cell_id", columns="round_chan_gene",
                                       values="spot_count", aggfunc="sum", fill_value=0))
    table = pd.concat(pivots, axis=1).fillna(0).astype(int)
    table.index.name = "cell_id"
    return table.rename(columns=lambda c: c.replace("Slac17a7", "Slc17a7"))


def sort_columns_by_round_channel(cxg: pd.DataFrame) -> pd.DataFrame:
    """Order ``R<N>-<channel>-<gene>`` columns by round, then channel; others go last."""

    def key(column: str):
        match = _LABEL.match(column)
        if not match:
            return (1, 0, 0, column)
        channel = match.group(2)
        return (0, int(match.group(1)), int(channel) if channel.isdigit() else 0, column)

    return cxg[sorted(cxg.columns, key=key)]


def plain_gene_table(cxg: pd.DataFrame) -> pd.DataFrame:
    """Collapse round-channel-gene columns to plain genes, summing genes imaged in >1 round."""

    return cxg.T.groupby(lambda c: c.rsplit("-", 1)[-1]).sum().T
