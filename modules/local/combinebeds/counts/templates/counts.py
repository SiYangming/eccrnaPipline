#!/usr/bin/env python

import platform
import yaml

import polars as pl

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "polars": pl.__version__
    }
}

with open("versions.yml", "w") as f:
    f.write(yaml.dump(versions))

# Main

max_shift = int("${max_shift}")
consider_strand = "${consider_strand}" == "true"
aggregation = "${aggregation}"
meta_id = "${meta.id}"
prefix = "${prefix}"
suffix = "${suffix}"

candidate_path = "${candidates}"
bed_paths = "${beds}".split()

columns = ["chr", "start", "end", "name", "score", "strand"]

try:
    df_candidates = pl.scan_csv(candidate_path, has_header=False, separator="\\t", new_columns=columns, raise_if_empty=True,
                                schema_overrides={"chr": pl.Utf8, "name": pl.Utf8, "score": pl.Utf8, "strand": pl.Utf8})
except pl.exceptions.NoDataError:
    print("No data in ${candidates}")
    with open(f"{prefix}.{suffix}", "w") as f:
        f.write('')
    exit(0)

df_candidates = df_candidates.select(columns)
df_candidates = df_candidates.with_columns(sample=pl.lit("candidate"), tool=pl.lit("candidate"), score=pl.lit(None))

try:
    df = pl.scan_csv(bed_paths, has_header=False, separator="\\t", new_columns=columns + ["sample", "tool"], raise_if_empty=True,
                     schema_overrides={"chr": pl.Utf8, "name": pl.Utf8, "score": pl.Utf8, "strand": pl.Utf8})
except pl.exceptions.NoDataError:
    print("No data in ${beds}")
    with open(f"{prefix}.{suffix}", "w") as f:
        f.write('')
    exit(0)

df_combined = pl.concat([df, df_candidates])

df_combined = df_combined.sort("end"  ).with_columns(end_group  =pl.col("end"  ).diff().fill_null(0).gt(max_shift).cum_sum())
df_combined = df_combined.sort("start").with_columns(start_group=pl.col("start").diff().fill_null(0).gt(max_shift).cum_sum())

df_candidates = df_combined.filter(pl.col("sample") == "candidate")
df = df_combined.filter(pl.col("sample") != "candidate")

group_cols = ["chr", "start_group", "end_group"] + (["strand"] if consider_strand else [])
df = df.join(df_candidates, on=group_cols, how="inner")
df = df.filter((pl.col("start") - pl.col("start_right")).abs() <= max_shift)
df = df.filter((pl.col("end") - pl.col("end_right")).abs() <= max_shift)

df = df.select(["chr", "start", "end", "strand", "start_group", "end_group", "sample", "tool", "score"])

df = df.group_by(["chr", "strand", "start_group", "end_group", "start", "end"]).len().join(df, on=group_cols, how="inner")

df = df.filter((pl.col("start") - pl.col("start_right")).abs() <= max_shift)
df = df.filter((pl.col("end") - pl.col("end_right")).abs() <= max_shift)
df = df.group_by(["chr", "start", "end", "strand", "start_group", "end_group", "sample", "tool"]).agg(score=pl.sum("score"))

try:
    df = df.collect().lazy()
except pl.exceptions.NoDataError:
    print("No data after processing")
    with open(f"{prefix}.{suffix}", "w") as f:
        f.write('')
    exit(0)

dfc = df.collect()
samples = sorted(dfc["sample"].unique().to_list())

# NOTE: polars pivot() panics in some polars builds on this data
# ("assertion left == right failed: impl error"); aggregate manually instead.
wide = {}
order = []
for row in dfc.iter_rows(named=True):
    key = (row["chr"], int(row["start"]), int(row["end"]),
           row["strand"], int(row["start_group"]), int(row["end_group"]))
    s = str(row["sample"])
    val = row["score"]
    try:
        v = float(val)
    except (TypeError, ValueError):
        v = 0.0
    if key not in wide:
        wide[key] = {}
        order.append(key)
    cur = wide[key].get(s)
    if cur is None:
        wide[key][s] = v
    elif aggregation == "max":
        wide[key][s] = max(cur, v)
    else:
        wide[key][s] = cur + v

# same grouping/dedup as original: group by (chr, strand, start_group,
# end_group) + per-sample values, keep first start/end
seen = {}
for key in order:
    chrom, start, end, strand, sg, eg = key
    vals = tuple(wide[key].get(s, 0.0) for s in samples)
    gkey = (chrom, strand, sg, eg, vals)
    if gkey not in seen:
        seen[gkey] = (chrom, start, end, strand, vals)

rows = sorted(seen.values(), key=lambda r: (r[0], r[1], r[2], r[3]))


def fmt(v):
    fv = float(v)
    return str(int(fv)) if fv.is_integer() else str(fv)


with open(f"{prefix}.{suffix}", "wt") as fh:
    fh.write("\\t".join(["id"] + samples) + "\\n")
    for chrom, start, end, strand, vals in rows:
        cid = f"{chrom}:{start}-{end}:{strand}"
        fh.write("\\t".join([cid] + [fmt(v) for v in vals]) + "\\n")
