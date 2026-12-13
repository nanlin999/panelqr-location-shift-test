"""Balanced household-day panel for the application (Section 6).

Window: 48 full weeks of 2013, Monday 2013-01-07 to Sunday 2013-12-08 (T = 336 days), so that the
interleaved-week split (odd weeks / even weeks, 168 days each) keeps tau*T1 an integer for tau in {0.25, 0.5, 0.75}.
Households: every day in the window has at least 46 valid half-hours (46 and 50 occur on clock-change days) and kWh > 0.
Regressors: hdd (heating degree days, base 15.5C, Heathrow TAVG), weekend, holiday (England and Wales bank holidays),
tou_high and tou_low = ToU-group indicator times the share of the day's half-hours with a High / Low price signal.

Usage: python -I data_processing/prep_lcl_panel.py lcl_daily.csv.gz weather.csv Tariffs.xlsx out.csv.gz
"""
import sys

import numpy as np
import pandas as pd


def main(daily_path, weather_path, tariff_path, out_path):
    start, end = pd.Timestamp("2013-01-07"), pd.Timestamp("2013-12-08")
    dates = pd.date_range(start, end)
    d = pd.read_csv(daily_path, parse_dates=["date"])
    d = d[(d.date >= start) & (d.date <= end) & (d.n_hh >= 46) & (d.kwh > 0)]
    cnt = d.groupby("LCLid").date.nunique()
    d = d[d.LCLid.isin(cnt[cnt == len(dates)].index)].copy()

    wx = pd.read_csv(weather_path, usecols=["DATE", "TAVG"], parse_dates=["DATE"]).rename(columns={"DATE": "date"})
    wx["tavg"] = pd.to_numeric(wx.TAVG, errors="coerce") / 10
    tar = pd.read_excel(tariff_path)
    tar["date"] = pd.to_datetime(tar.TariffDateTime).dt.normalize()
    sig = tar.groupby("date").Tariff.agg(high=lambda s: (s == "High").mean(), low=lambda s: (s == "Low").mean())
    hol = pd.to_datetime(["2013-03-29", "2013-04-01", "2013-05-06", "2013-05-27", "2013-08-26"])
    cal = pd.DataFrame({"date": dates}).merge(wx[["date", "tavg"]], on="date", how="left").merge(sig, on="date", how="left")
    assert cal.tavg.notna().all() and cal.high.notna().all()
    cal["t"] = np.arange(1, len(cal) + 1)
    cal["week"] = (cal.t - 1) // 7 + 1
    cal["hdd"] = np.maximum(15.5 - cal.tavg, 0)
    cal["weekend"] = (cal.date.dt.dayofweek >= 5).astype(int)
    cal["holiday"] = cal.date.isin(hol).astype(int)

    d = d.merge(cal, on="date")
    tou = (d.tariff == "ToU").astype(int)
    d["tou_high"], d["tou_low"] = tou * d.high, tou * d.low
    ids = {h: k + 1 for k, h in enumerate(sorted(d.LCLid.unique()))}
    d["id"] = d.LCLid.map(ids)
    d = d.sort_values(["id", "t"])
    out = d[["id", "LCLid", "tariff", "t", "week", "kwh", "hdd", "weekend", "holiday", "tou_high", "tou_low"]]
    out.to_csv(out_path, index=False, compression="gzip")
    print(f"balanced panel: n = {out.id.nunique():,} ({out.groupby('tariff').id.nunique().to_dict()}), T = {len(dates)}, rows {len(out):,}")


if __name__ == "__main__":
    main(*sys.argv[1:5])
