#!/usr/bin/env python3
import yaml
import glob
import os
import sys

def count_designs(main_dir: str, i: int) -> int:
    """
    Count total number of designs across all rounds from round_000 up to round_i (inclusive).
    Writes the total to main_dir/design_count/total_designs_round_XXX.txt.
    """
    total = 0
    print(f"\nCounting designs until round_{i:03}...")

    for r in range(i + 1):  # 0 .. i inclusive
        round_dir = f"round_{r:03d}"
        pattern = os.path.join(main_dir, round_dir, "*/mpnn/sequences_nr.yaml")
        for yaml_path in sorted(glob.glob(pattern)):
            with open(yaml_path) as f:
                data = yaml.safe_load(f)
            nkeys = len(data or {})
            pdb_dir = os.path.basename(os.path.dirname(os.path.dirname(yaml_path)))
            # print(f"  - {round_dir} / {pdb_dir}: {nkeys}")
            total += nkeys

    print(f"Total designs until round_{i:03d}: {total}")

    # Write total to file
    os.makedirs(os.path.join(main_dir, 'design_count'), exist_ok=True)
    outfile = os.path.join(main_dir, 'design_count', f"total_designs_round_{i:03}.txt")
    with open(outfile, "w") as f:
        f.write(str(total) + "\n")

    print(f"Written total to {outfile}\n")
    return total


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(f"Usage: {sys.argv[0]} <main_dir> <i>")
        sys.exit(1)

    main_dir = sys.argv[1]
    i = int(sys.argv[2])
    count_designs(main_dir, i)
