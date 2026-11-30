"""Extract user-configured Ahmed-body settings for the LaTeX report."""
from pathlib import Path
import re


CASE_DIR = Path(__file__).resolve().parents[1]
REPORT_DIR = CASE_DIR / "report"

# Function to read OpenFOAM key-value assignments from a file and return them as a dictionary
def read_assignments(path: Path) -> dict[str, str]:
    """Read simple OpenFOAM key-value assignments from a dictionary."""
    assignments = {}
    text = path.read_text(errors="replace") # Read the file content as text, replacing any errors with a placeholder character
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.DOTALL) # Remove multi-line comments (/* ... */) from the text using a regular expression
    text = re.sub(r"//.*$", "", text, flags=re.MULTILINE) # Remove single-line comments (// ...) from the text using a regular expression
    for match in re.finditer(r"^\s*([A-Za-z][A-Za-z0-9]*)\s+([^;{}\n]+?)\s*;", text, flags=re.MULTILINE): # Use a regular expression to find key-value assignments in the text, where the key is a valid identifier and the value is any non-empty string that does not contain semicolons, braces, or newlines
        key, value = match.groups()
        assignments[key.strip()] = value.strip()
    return assignments

# Function to escape special LaTeX characters in a string
# Basically, a dictionary of characters that need to be escaped in LaTeX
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

# Function to write a LaTeX table containing user-configured settings
def write_table() -> None:
    sources = (
        ("Workflow parameters", CASE_DIR / "system" / "workflowParams"),
        ("Case settings", CASE_DIR / "constant" / "caseSettings"),
    )
    rows = []
    for category, path in sources:
        for key, value in read_assignments(path).items():
            rows.append((category, key, value))

    control = read_assignments(CASE_DIR / "system" / "controlDict")
    for key in ("endTime", "deltaT"):
        if key in control:
            rows.append(("Control dictionary", key, control[key]))

    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    lines = [
        r"\begin{table}[h!]",
        r"\centering",
        r"\begin{tabularx}{\linewidth}{>{\raggedright\arraybackslash}p{0.23\linewidth}"
        r" >{\raggedright\arraybackslash}p{0.43\linewidth}"
        r" >{\raggedleft\arraybackslash}X}",
        r"\toprule",
        r"\textbf{Source} & \textbf{Parameter} & \textbf{Configured value} \\",
        r"\midrule",

    ]
    for category, key, value in rows:
        lines.append(
            f"{escape_latex(category)} & {escape_latex(key)} & "
            f"{escape_latex(value)} \\\\"
        )
    lines.extend((r"\bottomrule", r"\end{tabularx}", r"\caption{User-configured workflow, case, and time-stepping parameters.}", r"\end{table}"))
    (REPORT_DIR / "simulation_settings.tex").write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    write_table()
