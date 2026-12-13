"""Generate a per-wall-patch y+ summary table for the LaTeX report."""
from pathlib import Path
import math


CASE_DIR = Path(__file__).resolve().parents[1]
REPORT_DIR = CASE_DIR / "report"
YPLUS_DIR = CASE_DIR / "postProcessing" / "yPlus"


def escape_latex(value: str) -> str:
    replacements = (
        ("\\", r"\textbackslash{}"),
        ("_", r"\_"),
        ("&", r"\&"),
        ("%", r"\%"),
        ("$", r"\$"),
        ("#", r"\#"),
        ("{", r"\{"),
        ("}", r"\}"),
    )
    for old, new in replacements:
        value = value.replace(old, new)
    return value


def latest_data_file() -> Path:
    if not YPLUS_DIR.is_dir():
        raise FileNotFoundError(f"OpenFOAM y+ output directory not found: {YPLUS_DIR}")

    candidates = []
    for path in YPLUS_DIR.glob("*/yPlus.dat"):
        try:
            time = float(path.parent.name)
        except ValueError:
            continue
        candidates.append((time, path))

    if not candidates:
        raise FileNotFoundError(f"No yPlus.dat output found in {YPLUS_DIR}")

    return max(candidates, key=lambda candidate: candidate[0])[1]


def read_patch_statistics(path: Path) -> dict[str, tuple[float, float, float]]:
    statistics = {}
    for line_number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue

        columns = line.split()
        if len(columns) != 5:
            raise ValueError(f"Unexpected y+ data at {path}:{line_number}: {line}")

        try:
            values = tuple(float(columns[index]) for index in (0, 2, 3, 4))
        except ValueError as error:
            raise ValueError(
                f"Invalid numeric y+ data at {path}:{line_number}: {line}"
            ) from error

        if not all(math.isfinite(value) for value in values):
            raise ValueError(f"Non-finite y+ data at {path}:{line_number}: {line}")

        _, minimum, maximum, average = values
        statistics[columns[1]] = (minimum, maximum, average)

    if not statistics:
        raise ValueError(f"No wall-patch y+ statistics found in {path}")

    return statistics


def write_table() -> None:
    data_file = latest_data_file()
    statistics = read_patch_statistics(data_file)

    lines = [
        r"\begin{table}[h!]",
        r"\centering",
        r"\begin{tabularx}{\linewidth}{>{\raggedright\arraybackslash}X"
        r" >{\raggedleft\arraybackslash}r"
        r" >{\raggedleft\arraybackslash}r"
        r" >{\raggedleft\arraybackslash}r}",
        r"\toprule",
        r"\textbf{Wall patch} & \textbf{Minimum} & \textbf{Maximum} & "
        r"\textbf{Mean} \\",
        r"\midrule",
    ]
    for patch, (minimum, maximum, average) in sorted(statistics.items()):
        if patch.casefold() == "ground":
            continue
        lines.append(
            f"{escape_latex(patch)} & {minimum:.6g} & {maximum:.6g} & "
            f"{average:.6g} \\\\"
        )
    lines.extend((
        r"\bottomrule",
        r"\end{tabularx}",
        rf"\caption{{Calculated $y^+$ by wall patch at simulation time "
        rf"{escape_latex(data_file.parent.name)}.}}",
        r"\end{table}",
    ))

    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    (REPORT_DIR / "yplus.tex").write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    write_table()
