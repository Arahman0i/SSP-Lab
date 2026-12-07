import os; import argparse
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

def analyze_structure(filepath, symprec=1e-3):
    abs_path = os.path.abspath(filepath)
    if not os.path.exists(abs_path):
        raise FileNotFoundError(f"Structure file not found: {abs_path}")
    s = Structure.from_file(abs_path)
    sga = SpacegroupAnalyzer(s, symprec=symprec)
    prim = sga.find_primitive()
    conv = sga.get_conventional_standard_structure()
    a, b, c = s.lattice.abc
    alpha, beta, gamma = s.lattice.angles
    r_ratio = c / a
    u_param = (1 / 3) * (1 / r_ratio) ** 2 + 0.25
    rows = [
        ("Formula (Reduced)", s.composition.reduced_formula),
        ("Formula (Full)", s.composition.formula),
        ("Space Group", sga.get_space_group_symbol()),
        ("Total Atoms", f"{len(s)}"),
        ("Primitive Atoms", f"{len(prim)}"),
        ("Lattice a, b, c (Å)", f"{a:.4f}, {b:.4f}, {c:.4f}"),
        ("Angles α, β, γ (°)", f"{alpha:.3f}, {beta:.3f}, {gamma:.3f}"),
        ("Volume (Å³)", f"{s.volume:.3f}"),
        ("Density (g/cm³)", f"{s.density:.3f}"),
        ("Axial ratio, c/a", f"{r_ratio:.3f}"),
        ("Internal parameter, u", f"{u_param:.3f} (If hexagonal-wurtzite)")
    ]
    return {"filepath": abs_path, "structure": s, "primitive": prim, "conventional": conv, "rows": rows}

def print_table(title, rows):
    print(f"\n{title}")
    print(f"{'Property':<24} | {'Value':<32}")
    print("-" * 59)
    for prop, val in rows:
        print(f"{prop:<24} | {val:<32}")

def print_comparison_table(datasets):
    print("\n--- File Legend ---")
    for idx, data in enumerate(datasets, start=1):
        print(f"File {idx}: {data['filepath']}")
    col_width = 26
    for data in datasets:
        for _, val in data["rows"]:
            col_width = max(col_width, len(val) + 2)
    header = f"{'Property':<24}"
    for idx in range(1, len(datasets) + 1):
        header += f" | {f'File {idx}':<{col_width}}"
    print(f"\n{header}")
    print("-" * len(header))
    first_dataset = next(iter(datasets))
    prop_names = [prop for prop, _ in first_dataset["rows"]]
    all_values = [[val for _, val in data["rows"]] for data in datasets]
    for prop_name, vals in zip(prop_names, zip(*all_values)):
        row_str = f"{prop_name:<24}"
        for val in vals:
            row_str += f" | {val:<{col_width}}"
        print(row_str)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Analyze and compare crystal structure files using pymatgen.")
    parser.add_argument("--name", "-n", nargs="+", default=["POSCAR"], help="Path(s) to the structure file(s) (default: POSCAR)")
    parser.add_argument("--symprec", "-s", type=float, default=1e-3, help="Symmetry precision tolerance (default: 1e-3)")
    args = parser.parse_args()
    analyzed_data = [analyze_structure(filepath, args.symprec) for filepath in args.name]
    if len(analyzed_data) == 1:
        for data in analyzed_data:
            print_table(f"Structure Summary: {data['filepath']}", data["rows"])
    else:
        print_comparison_table(analyzed_data)
