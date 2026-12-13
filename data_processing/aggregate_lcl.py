"""Aggregate the Low Carbon London half-hourly smart-meter data to a household-day panel.

Input : data/raw/lcl/PartitionedLCLData.zip  (read member by member, never fully unzipped)
Output: data/derived/lcl_daily.csv.gz with columns
        LCLid, tariff (Std/ToU), date, kwh (daily total), n_hh (number of valid half-hours)

Usage: python -I data_processing/aggregate_lcl.py <path-to-zip> <output-csv.gz>
"""
import sys
import zipfile

import pandas as pd


def main(zip_path, out_path):
    parts = []
    with zipfile.ZipFile(zip_path) as zf:
        members = [m for m in zf.namelist() if m.lower().endswith(".csv")]
        print(f"{len(members)} csv members", flush=True)
        for k, m in enumerate(sorted(members)):
            with zf.open(m) as fh:
                for chunk in pd.read_csv(fh, chunksize=2_000_000, low_memory=False):
                    cols = {c.strip(): c for c in chunk.columns}
                    kcol = [c for c in chunk.columns if c.strip().lower().startswith("kwh")][0]
                    df = pd.DataFrame({
                        "LCLid": chunk[cols["LCLid"]],
                        "tariff": chunk[cols["stdorToU"]],
                        "dt": pd.to_datetime(chunk[cols["DateTime"]], errors="coerce"),
                        "kwh": pd.to_numeric(chunk[kcol], errors="coerce"),
                    }).dropna(subset=["dt", "kwh"])
                    df["date"] = df["dt"].dt.normalize()
                    parts.append(df.groupby(["LCLid", "tariff", "date"], as_index=False)
                                   .agg(kwh=("kwh", "sum"), n_hh=("kwh", "size")))
            if (k + 1) % 20 == 0:
                print(f"  processed {k + 1}/{len(members)} members", flush=True)
    daily = pd.concat(parts, ignore_index=True)
    # a household-day can span two members or chunks: re-aggregate
    daily = daily.groupby(["LCLid", "tariff", "date"], as_index=False).agg(kwh=("kwh", "sum"), n_hh=("n_hh", "sum"))
    daily.to_csv(out_path, index=False, compression="gzip")
    print(f"rows {len(daily)}, households {daily.LCLid.nunique()}, "
          f"dates {daily.date.min().date()} to {daily.date.max().date()}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
