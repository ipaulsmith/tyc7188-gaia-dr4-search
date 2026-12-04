"""The `dr4-multiples` command."""
from __future__ import annotations

import argparse
import subprocess
import sys

from . import __version__, catalog, paths, report

EXIT_OK = 0
EXIT_FAILED = 1      # a check failed, or the source id is not in the list
EXIT_USAGE = 2       # wrong arguments, package folder not found


def _parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="dr4-multiples",
        description="Check, re-run and query the Gaia DR4 search for systems of four or more stars "
                    "(the package of the paper).")
    p.add_argument("--version", action="version", version=f"dr4-multiples {__version__}")
    p.add_argument("--root", help="folder of the repository (default: found from the current folder)")
    sub = p.add_subparsers(dest="command", required=True, metavar="{check,reproduce,system}")

    sub.add_parser("check", help="compare the numbers of the paper with the output files",
                   description="Runs check_paper_numbers.py and returns its exit code.")

    r = sub.add_parser("reproduce", help="re-run the commands of the paper in a temporary copy and compare outputs",
                       description="Copies the files listed in SHA256SUMS to a temporary folder, runs there the commands of the "
                                   "README section 'Reproduce the paper step by step', compares every file they write with the "
                                   "committed one, then runs the number check. Nothing is written to the repository.")
    r.add_argument("--part", action="append", choices=_parts(), metavar="PART",
                   help="run one part only; may be given more than once. Parts: " + ", ".join(_parts()))
    r.add_argument("--list", action="store_true", help="print the commands of every part and exit")
    r.add_argument("--keep", action="store_true", help="keep the temporary folder")
    r.add_argument("--strict", action="store_true", help="exit with 1 if any written file differs")

    s = sub.add_parser("system", help="show the candidate system that has this Gaia DR4 source as a member",
                       description="Offline: looks the source up in candidates_final.csv (501 members of 244 "
                                   "candidate systems). With --live: applies the same rules to any Gaia DR4 source "
                                   "by querying the Gaia archive.")
    s.add_argument("source_id", help="Gaia DR4 source id (digits)")
    s.add_argument("--json", action="store_true", help="machine-readable output")
    s.add_argument("--live", action="store_true", help="query the Gaia archive instead of the published list")
    s.add_argument("--cache-dir", help="folder for archive answers in live mode (default: "
                                       f"${paths.ENV_CACHE}, else ~/.cache/dr4-multiples)")
    s.add_argument("--refresh", action="store_true", help="live mode: ask the archive again, ignore cached answers")
    return p


def _parts() -> list:
    from .reproduce import PARTS
    return list(PARTS)


def _check(root) -> int:
    return subprocess.run([sys.executable, "check_paper_numbers.py"], cwd=root).returncode


def _reproduce(root, args) -> int:
    from . import reproduce
    if args.list:
        print(reproduce.describe())
        return EXIT_OK
    return reproduce.run(root, parts=args.part, keep=args.keep, strict=args.strict)


def _system(root, args) -> int:
    sid = args.source_id.strip()
    if not sid.isdigit():
        print(f"'{args.source_id}' is not a Gaia source id: it must be a number.", file=sys.stderr)
        return EXIT_USAGE
    if args.live:
        from . import live
        try:
            rec = live.live_system(root, sid, paths.cache_dir(args.cache_dir), fresh=args.refresh)
        except live.LiveError as e:
            print(str(e), file=sys.stderr)
            return EXIT_FAILED
    else:
        try:
            rec = catalog.lookup(root, sid)
        except catalog.NotInList:
            print(f"Gaia DR4 {sid} is not a member of any of the candidate systems in {catalog.LIST_FILE}.",
                  file=sys.stderr)
            print("To apply the same rules to this star with a query of the Gaia archive, add --live.",
                  file=sys.stderr)
            return EXIT_FAILED
    print(report.to_json(rec) if args.json else report.to_text(rec))
    return EXIT_OK


def main(argv=None) -> int:
    args = _parser().parse_args(argv)
    try:
        root = paths.find_root(args.root)
    except paths.RootNotFound as e:
        print(str(e), file=sys.stderr)
        return EXIT_USAGE
    if args.command == "check":
        return _check(root)
    if args.command == "reproduce":
        return _reproduce(root, args)
    return _system(root, args)


if __name__ == "__main__":
    sys.exit(main())
