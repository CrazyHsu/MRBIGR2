#!/usr/bin/env python3
"""Did a headless Claude Code turn end on a usage limit, and when does the limit reset?

    python3 limit_status.py <turn stream.jsonl> [--now EPOCH]

Prints JSON {"limit": bool, "message": str | null, "reset_epoch": int | null}. The reset time is
read from result messages such as "You've hit your session limit · resets 3:40pm (Asia/Shanghai)".
"""
import argparse
import datetime as dt
import json
import re
import time
from zoneinfo import ZoneInfo

LIMIT = re.compile(r"\b(session|usage|weekly|daily|rate)\s+limit\b", re.I)
RESET = re.compile(
    r"resets\s+(?:at\s+|on\s+)?"
    r"(?:(?P<mon>[A-Za-z]{3})[A-Za-z]*\.?\s+(?P<day>\d{1,2}),?\s+(?:at\s+)?)?"
    r"(?P<hour>\d{1,2})(?::(?P<minute>\d{2}))?\s*(?P<ampm>am|pm)?\s*"
    r"\((?P<tz>UTC|[A-Za-z_]+(?:/[A-Za-z0-9_+-]+)+)\)",
    re.I,
)
MONTHS = ["jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec"]


def reset_epoch(text: str, now_epoch: float):
    match = RESET.search(text or "")
    if not match:
        return None
    try:
        tz = ZoneInfo(match["tz"])
    except Exception:
        return None
    now = dt.datetime.fromtimestamp(now_epoch, tz)
    hour, minute = int(match["hour"]), int(match["minute"] or 0)
    if match["ampm"]:
        hour = hour % 12 + (12 if match["ampm"].lower() == "pm" else 0)
    if hour > 23 or minute > 59:
        return None
    try:
        if match["mon"]:
            month = MONTHS.index(match["mon"][:3].lower()) + 1
            when = now.replace(month=month, day=int(match["day"]), hour=hour, minute=minute, second=0, microsecond=0)
            if when < now - dt.timedelta(days=180):
                when = when.replace(year=when.year + 1)
        else:
            when = now.replace(hour=hour, minute=minute, second=0, microsecond=0)
            if when < now - dt.timedelta(minutes=10):
                when += dt.timedelta(days=1)
    except ValueError:
        return None
    return int(when.timestamp())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stream")
    parser.add_argument("--now", type=float, default=None)
    args = parser.parse_args()
    result = None
    try:
        with open(args.stream, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                try:
                    event = json.loads(line)
                except ValueError:
                    continue
                if event.get("type") == "result":
                    result = event
    except FileNotFoundError:
        pass
    text = (result or {}).get("result") or ""
    limit = bool(result and result.get("is_error") and LIMIT.search(text))
    now = args.now if args.now is not None else time.time()
    print(json.dumps({"limit": limit, "message": text[:300] or None,
                      "reset_epoch": reset_epoch(text, now) if limit else None}))


if __name__ == "__main__":
    main()
