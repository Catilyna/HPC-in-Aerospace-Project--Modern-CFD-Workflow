"""Extract snappyHexMesh and checkMesh results for the LaTeX report."""
from pathlib import Path
import re


CASE_DIR = Path(__file__).resolve().parents[1]
REPORT_DIR = CASE_DIR / "report"
CHECK_MESH_LOG = CASE_DIR / "log.checkMesh"
SNAPPY_LOG = CASE_DIR / "log.snappyHexMesh"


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


def find(text: str, pattern: str) -> str | None:
    match = re.search(pattern, text, flags=re.MULTILINE | re.IGNORECASE)
    return match.group(1).strip() if match else None


def write_table() -> None:
    check_text = CHECK_MESH_LOG.read_text(errors="replace") if CHECK_MESH_LOG.exists() else ""
    snappy_text = SNAPPY_LOG.read_text(errors="replace") if SNAPPY_LOG.exists() else ""

    rows = []

    def add(metric: str, value: str, status: str = "") -> None:
        rows.append((metric, value, status))

    if check_text:
        for metric, pattern in (
            ("Points", r"^\s*points:\s*([0-9]+)"),
            ("Faces", r"^\s*faces:\s*([0-9]+)"),
            ("Cells", r"^\s*cells:\s*([0-9]+)"),
            ("Maximum aspect ratio", r"Max aspect ratio\s*=\s*([0-9.e+-]+)"),
            ("Maximum non-orthogonality", r"Mesh non-orthogonality Max:\s*([0-9.e+-]+)"),
            ("Average non-orthogonality", r"Mesh non-orthogonality Max:\s*[0-9.e+-]+\s+average:\s*([0-9.e+-]+)"),
            ("Maximum skewness", r"Max skewness\s*=\s*([0-9.e+-]+)"),
            ("Total volume", r"Total volume\s*=\s*([0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)"),
        ):
            value = find(check_text, pattern)
            if value:
                add(metric, value)
        add("checkMesh result", "Mesh OK" if re.search(r"^\s*Mesh OK\.\s*$", check_text, re.MULTILINE) else "Not OK")
    else:
        add("checkMesh result", "Log unavailable")

    if snappy_text:
        extrusion = re.findall(
            r"Extruding\s+([0-9]+)\s+out of\s+([0-9]+)\s+faces\s+\(([0-9.]+)%\)",
            snappy_text,
        )
        if extrusion:
            _, _, percentage = extrusion[-1]
            add("Wall-face extrusion coverage", f"{percentage}%", "Final layer pass")

        added = re.findall(
            r"Added\s+([0-9]+)\s+out of\s+([0-9]+)\s+cells\s+\(([0-9.]+)%\)",
            snappy_text,
        )
        if added:
            _, _, percentage = added[-1]
            add("Added layer-cell coverage", f"{percentage}%", "Final layer pass")

        final_balancing = snappy_text.rfind("Doing final balancing")
        patch_section_text = snappy_text[final_balancing:] if final_balancing >= 0 else ""
        patch_layers = []
        if patch_section_text:
            patch_layers = re.findall(
                r"^([^\s]+)\s+[0-9]+\s+([0-9.]+)\s+([0-9.e+-]+)\s+([0-9.]+)",
                patch_section_text,
                flags=re.MULTILINE,
            )
        for patch, layers, thickness, thickness_percentage in patch_layers:
            add(
                f"{patch.capitalize()} surface layer count",
                layers,
                f"{thickness} m overall thickness",
            )
            add(
                f"{patch.capitalize()} layer-stack coverage",
                f"{thickness_percentage}%",
            )

        if re.search(r"Finished meshing without any errors", snappy_text):
            add("snappyHexMesh result", "Finished without errors")
        else:
            add("snappyHexMesh result", "Completion could not be confirmed")
    else:
        add("snappyHexMesh result", "Log unavailable")

    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    lines = [
        r"\begin{table}[h!]",
        r"\centering",
        r"\begin{tabularx}{\linewidth}{>{\raggedright\arraybackslash}p{0.34\linewidth}"
        r" >{\raggedleft\arraybackslash}p{0.26\linewidth}"
        r" >{\raggedright\arraybackslash}X}",
        r"\toprule",
        r"\textbf{Metric} & \textbf{Value} & \textbf{Note} \\",
        r"\midrule",
    ]
    for metric, value, status in rows:
        lines.append(
            f"{escape_latex(metric)} & {escape_latex(value)} & "
            f"{escape_latex(status)} \\\\"
        )
    lines.extend((
        r"\bottomrule",
        r"\end{tabularx}",
        r"\caption{Mesh size and quality checks extracted from the OpenFOAM mesh logs.}",
        r"\end{table}",
    ))
    (REPORT_DIR / "mesh_quality.tex").write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    write_table()
