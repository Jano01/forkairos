"""Command line of forkairos, for runs without the app (a terminal, Slurm, cron).

    forkairos fetch wrf_saag --basin cuenca.gpkg --start 2020-06-17 --end 2020-06-19 \\
        --work-dir outputs/cuencas/x/trabajo --cache-dir /scratch/forkairos_cache --workers 4
    forkairos resume outputs/cuencas/x/trabajo/jobs/<job>
    forkairos prefetch-wrf --basin a.gpkg --basin b.gpkg --start ... --end ... [--dry-run]
    forkairos figure figura.spec.json -o figura.pdf [--lang en] [--max-frames 5000]

``fetch`` writes the same job folder as the app (``job.json``, ``log.txt``, ``status.json``,
``result.nc`` and its provenance) and runs it in this process: the exit code is 0 when the
result is written, 1 otherwise, so a scheduler can tell. ``resume`` runs a job again: what is
in the cache is not downloaded twice. ``prefetch-wrf`` downloads into the cache, once, the
WRF-SAAG window that contains every basin given; their ``fetch`` is then cut from it.

Nothing here needs a cluster, MPI or Slurm: the same commands run on a laptop.
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path


def _basin(args):
    from forkairos.app import core
    if args.basin and args.bbox:
        raise SystemExit("give --basin or --bbox, not both")
    if args.bbox:
        return core.basin_from_bbox(tuple(args.bbox)), args.name or "bbox"
    if not args.basin:
        raise SystemExit("give --basin FILE or --bbox W S E N")
    return core.read_basin(args.basin), args.name or Path(args.basin).stem


def _max_mb(v: str) -> float | None:
    return None if v.lower() in ("none", "no", "inf") else float(v)


def cmd_fetch(args) -> int:
    from forkairos.app import core, runner
    P = core.providers()
    if args.provider not in P:
        raise SystemExit(f"unknown provider {args.provider!r}; one of: {', '.join(sorted(P))}")
    basin, name = _basin(args)
    variables = args.variables.split(",") if args.variables else list(P[args.provider].default)
    job = core.new_job(args.work_dir, P[args.provider], basin, name, args.buffer_km, args.start, args.end,
                       variables, pressure_levels=args.levels, local_path=args.local_path,
                       cache_root=args.cache_dir, max_mb=args.max_mb, humidity=args.humidity,
                       workers=args.workers, negative_humidity=args.negative_humidity, max_gap_h=args.max_gap_h)
    print(f"[forkairos] job {job}", flush=True)
    code = runner.main([str(job)])
    state = core.read_job(job)
    print(json.dumps({"job": str(job), "state": state.get("state"), "result": state.get("result"),
                      "error": state.get("error"), "seconds": state.get("seconds")}, default=str), flush=True)
    return code


def cmd_resume(args) -> int:
    from forkairos.app import core, runner
    code = runner.main([str(args.job)])
    state = core.read_job(args.job)
    print(json.dumps({"job": str(args.job), "state": state.get("state"), "result": state.get("result"),
                      "error": state.get("error")}, default=str), flush=True)
    return code


def cmd_prefetch_wrf(args) -> int:
    import geopandas as gpd  # noqa: F401  (read_basin)
    from forkairos import Domain
    from forkairos.adapters import wrf_saag
    from forkairos.app import core
    cache = Path(args.cache_dir or core.default_cache_root()) / ".cache_wrf_saag"
    domains = [Domain(gdf=core.read_basin(b), buffer_km=args.buffer_km, name=Path(b).stem) for b in args.basin]
    variables = args.variables.split(",") if args.variables else None
    source = wrf_saag.HttpSource(workers=args.workers)
    if args.dry_run:
        w = wrf_saag.union_window(domains, cache, source)
        reqs = wrf_saag.plan(domains[0], args.start, args.end, variables, cache, source, window=w)
        alone = sum(wrf_saag.traffic_mb(wrf_saag.plan(d, args.start, args.end, variables, cache, source))
                    for d in domains)
        print(json.dumps({"window": list(w), "files": len(reqs), "MB_to_download": wrf_saag.traffic_mb(reqs),
                          "MB_if_each_basin_alone": round(alone, 1)}), flush=True)
        return 0
    stats = wrf_saag.prefetch(domains, args.start, args.end, variables, cache, max_mb=args.max_mb, source=source)
    print(json.dumps(stats, default=str), flush=True)
    return 0


def cmd_figure(args) -> int:
    from forkairos.viz import render_mpl, scene
    from forkairos.viz.spec import FigureSpec
    spec = FigureSpec.from_json(args.spec)
    changed = scene.check_record(spec)
    for c in changed:
        print(f"[forkairos] warning: {c}", file=sys.stderr, flush=True)
    for name in ("lang", "dpi", "width_mm", "style", "max_frames", "fps"):
        v = getattr(args, name)
        if v is not None:
            setattr(spec, name, v)
    out = args.out or Path(args.spec).with_name(Path(args.spec).name.replace(".spec.json", "") + ".png")
    rec = render_mpl.save(spec, out, write_spec=not args.no_spec)
    print(json.dumps({"figure": str(out), "warnings": rec.get("warnings", []) + changed,
                      "frames": rec.get("frames")}, ensure_ascii=False), flush=True)
    return 0


def main(argv: list[str] | None = None) -> int:
    from forkairos import humidity
    from forkairos.adapters import wrf_saag
    ap = argparse.ArgumentParser(prog="forkairos", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p):
        p.add_argument("--basin", help="basin file (GeoPackage, GeoJSON, KML, shapefile .zip)")
        p.add_argument("--bbox", type=float, nargs=4, metavar=("W", "S", "E", "N"), help="lon/lat box instead")
        p.add_argument("--name")
        p.add_argument("--buffer-km", type=float, default=5.0)

    f = sub.add_parser("fetch", help="download a product for a basin (an app job, run here)")
    f.add_argument("provider", help="provider key, as in the app (wrf_saag, era5_arco, era5_cds, ...)")
    common(f)
    f.add_argument("--start", required=True)
    f.add_argument("--end", required=True)
    f.add_argument("--variables", help="comma-separated (default: the provider's)")
    f.add_argument("--levels", type=int, nargs="*", help="pressure levels, hPa")
    f.add_argument("--local-path", help="product file, for the provider 'local'")
    f.add_argument("--work-dir", default="outputs/app", help="the jobs go in WORK_DIR/jobs")
    f.add_argument("--cache-dir", help="where the .cache_* folders are (default $FORKAIROS_CACHE or here)")
    f.add_argument("--workers", type=int, default=wrf_saag.DEFAULT_WORKERS,
                   help=f"WRF-SAAG requests at once, 1-{wrf_saag.MAX_STREAMS} (NCAR GDEX limit per user)")
    f.add_argument("--max-mb", type=_max_mb, default=2000.0, help="WRF-SAAG traffic limit (MB, or 'none')")
    f.add_argument("--humidity", choices=humidity.POLICIES, default="error",
                   help="hurs above saturation: error (refuse), clip (limit to 100 %% in forcings), "
                        "preserve (keep, with warnings)")
    f.add_argument("--negative-humidity", choices=humidity.NEGATIVE_POLICIES, default="error",
                   help="WRF-SAAG Q2 < 0: error (refuse), clip_zero, interpolate (short gaps in time)")
    f.add_argument("--max-gap-h", type=int, default=humidity.MAX_GAP_H,
                   help="longest run of hours 'interpolate' fills (default %(default)s)")
    f.set_defaults(func=cmd_fetch)

    r = sub.add_parser("resume", help="run a job again (the cache is reused)")
    r.add_argument("job", type=Path)
    r.set_defaults(func=cmd_resume)

    w = sub.add_parser("prefetch-wrf", help="download once the WRF-SAAG window of several basins")
    w.add_argument("--basin", action="append", required=True, help="repeat for each basin")
    w.add_argument("--buffer-km", type=float, default=5.0)
    w.add_argument("--start", required=True)
    w.add_argument("--end", required=True)
    w.add_argument("--variables")
    w.add_argument("--cache-dir")
    w.add_argument("--workers", type=int, default=wrf_saag.DEFAULT_WORKERS)
    w.add_argument("--max-mb", type=_max_mb, default=2000.0)
    w.add_argument("--dry-run", action="store_true", help="only the window and the traffic, no download")
    w.set_defaults(func=cmd_prefetch_wrf)

    g = sub.add_parser("figure", help="draw a figure from its JSON spec (PNG, SVG, PDF or GIF); needs forkairos[viz]")
    g.add_argument("spec", type=Path, help="a .spec.json (as written next to every figure)")
    g.add_argument("-o", "--out", type=Path, help="output file; its extension picks the format")
    g.add_argument("--lang", choices=("es", "en"))
    g.add_argument("--dpi", type=int)
    g.add_argument("--width-mm", type=float)
    g.add_argument("--style", choices=("publication", "outreach"))
    g.add_argument("--fps", type=float)
    g.add_argument("--max-frames", type=int, help="animation frame limit (default of the spec: 2000)")
    g.add_argument("--no-spec", action="store_true", help="do not write the .spec.json next to the output")
    g.set_defaults(func=cmd_figure)

    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, stream=sys.stdout, format="%(asctime)s %(levelname)s %(message)s")
    try:
        return args.func(args)
    except ValueError as exc:
        print(f"[forkairos] error: {exc}", file=sys.stderr, flush=True)
        return 1


if __name__ == "__main__":
    sys.exit(main())
