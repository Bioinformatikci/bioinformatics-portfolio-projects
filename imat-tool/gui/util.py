"""Small helpers: formatting, TSV reading, file actions (no UI state)."""
from __future__ import annotations

import csv
import inspect
import math
import re
import subprocess
import zipfile
from datetime import datetime
from pathlib import Path


def fmt_int(value) -> str:
    try:
        return f"{int(value):,}"
    except (TypeError, ValueError):
        return "—"


def fmt_created(value) -> str:
    try:
        moment = datetime.fromisoformat(str(value))
    except ValueError:
        return str(value)
    return moment.strftime("%d %b %Y, %H:%M")


def fmt_elapsed(seconds: float) -> str:
    seconds = int(max(seconds, 0))
    hours, rest = divmod(seconds, 3600)
    minutes, secs = divmod(rest, 60)
    return f"{hours}:{minutes:02d}:{secs:02d}" if hours else f"{minutes:02d}:{secs:02d}"


def safe_name(name: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", Path(name).name).strip("._")
    return cleaned or "file"


def _number(text: str):
    if text is None or text == "":
        return None
    try:
        value = float(text)
    except ValueError:
        return text
    if math.isnan(value):
        return None
    if math.isinf(value):
        return "∞" if value > 0 else "−∞"
    if value.is_integer() and re.fullmatch(r"-?\d+", text):
        return int(value)
    return value


def read_tsv(path: Path, sort_by: str | None = None, limit: int | None = None) -> tuple[list[str], list[dict]]:
    """Read a TSV into (header, rows) with numbers converted; optionally sorted and cut."""
    path = Path(path)
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader, [])
        rows = [{h: _number(v) for h, v in zip(header, row)} for row in reader if row]
    if sort_by and sort_by in header:
        def key(row):
            value = row.get(sort_by)
            return (value is None or isinstance(value, str), value if isinstance(value, (int, float)) else 0)
        rows.sort(key=key)
    if limit is not None:
        rows = rows[:limit]
    return header, rows


def min_fisher_p(n_case: int, n_control: int) -> float:
    """Smallest two-sided Fisher p-value any presence/absence pattern can reach for these group sizes."""
    if n_case < 1 or n_control < 1:
        return 1.0
    total = n_case + n_control
    best = 1.0
    for present in range(1, total):
        lo, hi = max(0, present - n_control), min(present, n_case)
        denominator = math.comb(total, present)
        probs = [math.comb(n_case, k) * math.comb(n_control, present - k) / denominator for k in range(lo, hi + 1)]
        for observed in probs:
            p = sum(q for q in probs if q <= observed * (1 + 1e-7))
            best = min(best, p)
    return min(best, 1.0)


def open_folder(path: Path) -> None:
    subprocess.Popen(["xdg-open", str(path)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def zip_folder(folder: Path, destination_dir: Path) -> Path:
    folder = Path(folder)
    destination_dir.mkdir(parents=True, exist_ok=True)
    target = destination_dir / f"{folder.parent.name}_{folder.name}.zip"
    with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for file in sorted(folder.rglob("*")):
            if file.is_file() and "checkpoints" not in file.relative_to(folder).parts:
                archive.write(file, Path(folder.parent.name, folder.name, file.relative_to(folder)))
    return target


def is_within(path: Path, *roots: Path) -> bool:
    resolved = Path(path).resolve()
    for root in roots:
        try:
            resolved.relative_to(Path(root).resolve())
            return True
        except ValueError:
            continue
    return False


def call_with_supported(function, *args, **optional):
    """Call function, passing only the optional keyword arguments its signature accepts."""
    try:
        parameters = inspect.signature(function).parameters
    except (TypeError, ValueError):
        parameters = {}
    accepts_any = any(p.kind is inspect.Parameter.VAR_KEYWORD for p in parameters.values())
    kwargs = {k: v for k, v in optional.items() if accepts_any or k in parameters}
    return function(*args, **kwargs)
