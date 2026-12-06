#!/usr/bin/env python3
# SPDX-License-Identifier: BSD-3-Clause
"""FlashEDA OpenROAD QoR Closure benchmark & Innovus alignment harness (W5-B)."""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
from pathlib import Path


def parse_resource_file(path: Path) -> dict:
    info = {}
    if not path.exists():
        return info
    txt = path.read_text(errors="replace")
    m = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", txt)
    if m:
        info["peak_rss_gib"] = round(int(m.group(1)) / (1024.0 * 1024.0), 3)
    m = re.search(r"Elapsed \(wall clock\) time.*?:\s*(.+)", txt)
    if m:
        info["elapsed_str"] = m.group(1).strip()
    return info


def parse_stage_timers(log_path: Path) -> dict:
    stages = {}
    if not log_path.exists():
        return stages
    for line in log_path.read_text(errors="replace").splitlines():
        m = re.match(r"^STAGE_TIMER\s+(\S+)\s+([0-9.]+)\s+s", line)
        if m:
            stages[m.group(1)] = float(m.group(2))
    return stages


def run_openroad(
    openroad_bin: Path,
    test_dir: Path,
    driver_tcl: Path,
    env_extra: dict,
    out_dir: Path,
) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    results_dir = out_dir / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    out_json = out_dir / "qor_metrics.json"
    log_path = out_dir / "openroad.log"
    res_path = out_dir / "resource.txt"

    env = os.environ.copy()
    env.update({k: str(v) for k, v in env_extra.items()})
    env["RESULTS_DIR"] = str(results_dir)
    env["OUT_JSON"] = str(out_json)

    cmd = [
        "/usr/bin/time",
        "-v",
        "-o",
        str(res_path),
        str(openroad_bin),
        "-no_splash",
        "-no_init",
        "-exit",
        str(driver_tcl),
    ]
    t0 = time.monotonic()
    with open(log_path, "w") as lf:
        proc = subprocess.run(cmd, cwd=str(test_dir), env=env, stdout=lf, stderr=subprocess.STDOUT)
    wall_s = round(time.monotonic() - t0, 3)

    record = {
        "exit_code": proc.returncode,
        "wall_s": wall_s,
        "stages_s": parse_stage_timers(log_path),
        **parse_resource_file(res_path),
    }
    if out_json.exists():
        record["metrics"] = json.loads(out_json.read_text())
    else:
        record["metrics"] = None
    return record


def cmd_e2e(args):
    repo = Path(args.repo).resolve()
    openroad_bin = Path(args.bin).resolve()
    out_root = Path(args.out).resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    driver_tcl = repo / "tools/flasheda/qor_flow_driver.tcl"
    test_dir = repo / "test"

    summary = {"mode": args.mode, "threads": args.threads, "bonnroute": args.bonnroute, "runs": {}}
    for design in args.designs:
        env_extra = {
            "DESIGN": design,
            "QOR_MODE": args.mode,
            "THREADS": args.threads,
            "USE_BONNROUTE": args.bonnroute,
        }
        if args.compact_cap is not None:
            env_extra["COMPACT_DENSITY_CAP"] = args.compact_cap
        if args.cong_weight is not None:
            env_extra["GPL_CONG_WEIGHT"] = args.cong_weight
        if args.pa_weight is not None:
            env_extra["GPL_PA_WEIGHT"] = args.pa_weight

        run_dir = out_root / f"{design}_{args.mode}_{args.threads}t"
        rec = run_openroad(openroad_bin, test_dir, driver_tcl, env_extra, run_dir)
        summary["runs"][design] = rec
        m = rec.get("metrics") or {}
        print(
            f"[{design} {args.mode} {args.threads}T] exit={rec['exit_code']} wall={rec['wall_s']}s "
            f"rss={rec.get('peak_rss_gib')}GiB insts={m.get('logical_inst_count')} "
            f"area={m.get('stdcell_area_um2')} env={m.get('envelope_p5_p95_mm2')}mm2 "
            f"wl={m.get('routed_wl_um')}um vias={m.get('signal_vias')} "
            f"wns={m.get('setup_wns_ns')}ns r2r={m.get('reg2reg_wns_ns')}ns "
            f"hold={m.get('hold_wns_ns')}ns skew={m.get('clock_skew_ns')}ns "
            f"diodes={m.get('diode_count')} drv={m.get('drt_drv')} ant={m.get('ant_errors')}",
            flush=True,
        )

    out_summary = out_root / f"summary_{args.mode}_{args.threads}t.json"
    out_summary.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Wrote {out_summary}")


def cmd_same_cts(args):
    repo = Path(args.repo).resolve()
    openroad_bin = Path(args.bin).resolve()
    out_root = Path(args.out).resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    align_tcl = repo / "tools/flasheda/same_cts_align.tcl"
    test_dir = repo / "test"

    extract_dir = out_root / "extracted"
    extract_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(args.archive, "r:gz") as tf:
        members = [
            m for m in tf.getmembers()
            if os.path.basename(m.name) in {"cts.def", "final.def", "final.sdc"}
        ]
        tf.extractall(path=extract_dir, members=members)

    def find_file(fname):
        matches = list(extract_dir.rglob(fname))
        if not matches:
            raise FileNotFoundError(f"{fname} not found in {args.archive}")
        return matches[0]

    cts_def = find_file("cts.def")
    final_def = find_file("final.def")
    final_sdc = find_file("final.sdc")

    res = {}
    # 1. Score Innovus final.def with OpenRCX + OpenSTA
    res["innovus_final_scored"] = run_openroad(
        openroad_bin,
        test_dir,
        align_tcl,
        {"MODE": "score_final", "DEF_FILE": final_def, "SDC_FILE": final_sdc, "THREADS": args.threads},
        out_root / "innovus_scored",
    )
    # 2. Route Innovus cts.def with OpenROAD BonnRoute and score with same OpenRCX + OpenSTA
    res["openroad_from_innovus_cts"] = run_openroad(
        openroad_bin,
        test_dir,
        align_tcl,
        {
            "MODE": "route_from_cts",
            "DEF_FILE": cts_def,
            "SDC_FILE": final_sdc,
            "THREADS": args.threads,
            "USE_BONNROUTE": args.bonnroute,
            "OUT_DEF": out_root / "openroad_from_cts" / "routed.def",
        },
        out_root / "openroad_from_cts",
    )

    out_summary = out_root / "same_cts_alignment.json"
    out_summary.write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)

    p_e2e = sub.add_parser("e2e")
    p_e2e.add_argument("--repo", default="/root/openroad-qor-closure-20261206")
    p_e2e.add_argument("--bin", required=True)
    p_e2e.add_argument("--out", required=True)
    p_e2e.add_argument("--mode", default="baseline")
    p_e2e.add_argument("--threads", type=int, default=8)
    p_e2e.add_argument("--bonnroute", type=int, default=1)
    p_e2e.add_argument("--compact-cap", type=float, default=None)
    p_e2e.add_argument("--cong-weight", type=float, default=None)
    p_e2e.add_argument("--pa-weight", type=float, default=None)
    p_e2e.add_argument("--designs", nargs="+", default=["ibex_sky130hd", "jpeg_sky130hd"])
    p_e2e.set_defaults(func=cmd_e2e)

    p_cts = sub.add_parser("same-cts")
    p_cts.add_argument("--repo", default="/root/openroad-qor-closure-20261206")
    p_cts.add_argument("--bin", required=True)
    p_cts.add_argument("--archive", required=True)
    p_cts.add_argument("--out", required=True)
    p_cts.add_argument("--threads", type=int, default=4)
    p_cts.add_argument("--bonnroute", type=int, default=1)
    p_cts.set_defaults(func=cmd_same_cts)

    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
