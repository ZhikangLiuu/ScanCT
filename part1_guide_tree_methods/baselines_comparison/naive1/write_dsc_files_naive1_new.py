import argparse
import os
from typing import List, Tuple


def _parse_var_line(line: str) -> Tuple[int, str, str]:
    """
    Variable line format (as in 87sub5000/*.dsc):
      2583 "Sex" "s"

    Returns (idx, name, vtype).
    """
    s = line.strip()
    if not s:
        raise ValueError("Empty variable line")
    parts = s.split()
    if len(parts) < 3:
        raise ValueError(f"Unrecognized variable line: {line!r}")
    idx = int(parts[0])
    name = parts[1].strip('"')
    vtype = parts[2].strip('"')
    return idx, name, vtype


def _format_var_line(idx: int, name: str, vtype: str) -> str:
    return f'{idx} "{name}" "{vtype}"\n'


def transform_dsc_lines(lines: List[str]) -> List[str]:
    """
    Keep header (first 3 lines) unchanged, remove variables 'Sex' and 'Age_interval',
    and renumber variable indices sequentially starting at 1.
    """
    if len(lines) < 4:
        raise ValueError("DSC file too short (expected header + variables).")

    header = lines[:3]
    var_lines = lines[3:]

    kept_vars: List[Tuple[str, str]] = []
    for line in var_lines:
        line = line.strip()
        if not line:
            continue
        _, name, vtype = _parse_var_line(line)
        if name in {"Sex", "Age_interval"}:
            continue
        kept_vars.append((name, vtype))

    out = list(header)
    for new_idx, (name, vtype) in enumerate(kept_vars, start=1):
        out.append(_format_var_line(new_idx, name, vtype))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(
        description=(
            "Create DSC files in naive1_new/ by copying from 87sub5000/, "
            "removing Sex and Age_interval variables."
        )
    )
    ap.add_argument(
        "--src-root",
        default="/path/to/project/87sub5000",
        help="Path to 87sub5000 (source) folder containing subtype/group/*.dsc",
    )
    ap.add_argument(
        "--dst-root",
        default="/path/to/project/naive1/naive1_new",
        help="Path to naive1_new (destination) folder",
    )
    ap.add_argument(
        "--groups",
        default="G1,G2,G3",
        help="Comma-separated groups to process (default: G1,G2,G3)",
    )
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="Print what would be written without creating files",
    )
    args = ap.parse_args()

    src_root = os.path.abspath(args.src_root)
    dst_root = os.path.abspath(args.dst_root)
    groups = [g.strip() for g in args.groups.split(",") if g.strip()]

    if not os.path.isdir(src_root):
        raise FileNotFoundError(f"Source root not found: {src_root}")
    if not os.path.isdir(dst_root):
        raise FileNotFoundError(f"Destination root not found: {dst_root}")

    subtypes = [d for d in os.listdir(dst_root) if os.path.isdir(os.path.join(dst_root, d))]
    subtypes.sort()

    wrote = 0
    skipped = 0

    for subtype in subtypes:
        for group in groups:
            src_dsc = os.path.join(src_root, subtype, group, f"{group}.dsc")
            dst_dir = os.path.join(dst_root, subtype, group)
            dst_dsc = os.path.join(dst_dir, f"{group}.dsc")

            if not os.path.isfile(src_dsc):
                skipped += 1
                print(f"SKIP (missing source): {src_dsc}")
                continue
            if not os.path.isdir(dst_dir):
                skipped += 1
                print(f"SKIP (missing dest dir): {dst_dir}")
                continue

            with open(src_dsc, "r") as f:
                in_lines = f.readlines()
            out_lines = transform_dsc_lines(in_lines)

            if args.dry_run:
                print(f"DRY RUN: would write {dst_dsc} (from {src_dsc})")
                wrote += 1
                continue

            with open(dst_dsc, "w") as f:
                f.writelines(out_lines)
            wrote += 1
            print(f"WROTE: {dst_dsc}")

    print(f"\nDone. Wrote {wrote} DSC files. Skipped {skipped}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


