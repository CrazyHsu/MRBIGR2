#!/usr/bin/env python3
"""Night-window arithmetic for run_queue.sh.

    python3 queue_window.py --start 00:00 --latest-start 08:00 --stop 10:00 --tz Asia/Shanghai \
        --now EPOCH [--after EPOCH] [--stop-after EPOCH] \
        [--extra "YYYY-mm-ddTHH:MM/YYYY-mm-ddTHH:MM/YYYY-mm-ddTHH:MM" ...]

Prints "<start> <latest start> <stop>" (epoch seconds) of the window to use next: among the daily
windows and any one-off --extra windows (start/latest start/stop, local time in --tz) whose latest
start is not yet past at --now, whose start is not before --after and which are still open after
--stop-after, the one usable earliest; when several are usable at the same moment, the one that
stays open longest. --stop-after is how a run waiting for a usage-limit reset skips the windows
that close before that reset.

Extra windows are also read from extra_windows.txt next to this script (one START/LATEST/STOP per
line, "#" starts a comment; QUEUE_EXTRA_FILE overrides the path). The queue calls this script before
every start and resume, so a window added to the file takes effect without restarting a running
queue (added 2026-10-04 for the two-agent series).
"""
import argparse
import datetime as dt
import os
from pathlib import Path
from zoneinfo import ZoneInfo

EXTRA_FILE = Path(os.environ.get("QUEUE_EXTRA_FILE", Path(__file__).resolve().parent / "extra_windows.txt"))


def file_extras(path=EXTRA_FILE):
    """One-off windows listed in the extra-windows file (missing file: none)."""
    path = Path(path)
    if not path.is_file():
        return []
    lines = (line.split("#", 1)[0].strip() for line in path.read_text(encoding="utf-8").splitlines())
    return [line for line in lines if line]


def _at(day, hhmm, tz):
    hour, minute = map(int, hhmm.split(":"))
    return dt.datetime.combine(day, dt.time(hour, minute), tz)


def _daily(now_dt, start, latest, stop, tz, days=30):
    for offset in range(-1, days):
        day = now_dt.date() + dt.timedelta(days=offset)
        s = _at(day, start, tz)
        l = _at(day, latest, tz)
        e = _at(day, stop, tz)
        if l <= s:
            l += dt.timedelta(days=1)
        while e <= l:
            e += dt.timedelta(days=1)
        yield s, l, e


def _extra(spec, tz):
    parts = [dt.datetime.fromisoformat(p).replace(tzinfo=tz) for p in spec.split("/")]
    if len(parts) != 3 or not parts[0] <= parts[1] <= parts[2]:
        raise ValueError(f"extra window must be start/latest/stop in order: {spec}")
    return tuple(parts)


def next_window(now, start, latest, stop, zone, after=None, extras=(), stop_after=None):
    tz = ZoneInfo(zone)
    now_dt = dt.datetime.fromtimestamp(now, tz)
    candidates = list(_daily(now_dt, start, latest, stop, tz)) + [_extra(x, tz) for x in extras]
    usable = [(s, l, e) for s, l, e in candidates
              if now_dt <= l and (after is None or s.timestamp() >= after)
              and (stop_after is None or e.timestamp() > stop_after)]
    if not usable:
        raise RuntimeError("no window found")
    s, l, e = min(usable, key=lambda w: (max(w[0], now_dt), -w[2].timestamp()))
    return int(s.timestamp()), int(l.timestamp()), int(e.timestamp())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--start", required=True)
    parser.add_argument("--latest-start", required=True)
    parser.add_argument("--stop", required=True)
    parser.add_argument("--tz", default="Asia/Shanghai")
    parser.add_argument("--now", type=float, required=True)
    parser.add_argument("--after", type=float, default=None)
    parser.add_argument("--extra", action="append", default=[])
    parser.add_argument("--stop-after", type=float, default=None,
                        help="only windows that are still open after this epoch (e.g. a usage-limit reset)")
    args = parser.parse_args()
    print(*next_window(args.now, args.start, args.latest_start, args.stop, args.tz, args.after,
                       args.extra + file_extras(), args.stop_after))


if __name__ == "__main__":
    main()
