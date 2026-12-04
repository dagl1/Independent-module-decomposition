from __future__ import annotations

from typing import Pattern
from pathlib import Path
import re


def parse_side(side) -> list[tuple[str, float]]:
    result = []
    for term in side.split(" + "):
        match = re.match(r"(\d+\.?\d*)\s+(.*)", term.strip())
        if match:
            coef, species = match.groups()
            result.append((species.strip(), float(coef)))
        else:
            result.append((term.strip(), 1.0))
    return result


def decompose_reaction_formula(
    formula: str,
) -> tuple[list[tuple[str, float]], list[tuple[str, float]]]:
    reactants_str, products_str = formula.split("-->")
    reactants = parse_side(reactants_str)
    products = parse_side(products_str)
    return reactants, products


def extract_stoichiometry_from_formula(formula: str) -> dict[str, float]:
    reactants, products = decompose_reaction_formula(formula)
    stoichiometry = {}
    for species, coef in reactants:
        stoichiometry[species.strip()] = -coef
    for species, coef in products:
        stoichiometry[species.strip()] = coef
    return stoichiometry


def find_all_files_of_task(
    directory: str,
    task_id: int,
    file_extension: str = ".json",
    prefix: str = "results",
    sample_separator: str = "_Sample",
    task_separator: str = "_Task_",
):
    compiled_pattern = get_file_pattern(
        task_id, file_extension, prefix, sample_separator, task_separator
    )

    for file_path in Path(directory).iterdir():
        if file_path.is_file() and compiled_pattern.match(file_path.name):
            yield file_path


def get_file_pattern(
    task_id: int | None,
    file_extension: str = ".json",
    prefix: str = "results",
    sample_separator: str = "_Sample",
    task_separator: str = "_Task_",
) -> Pattern[str]:
    if task_id is None:
        return re.compile(
            rf"^{re.escape(prefix)}"
            rf"{re.escape(task_separator)}(\d+)"
            rf"{re.escape(sample_separator)}\d+"
            rf"{re.escape(file_extension)}$"
        )

    return re.compile(
        rf"^{re.escape(prefix)}"
        rf"{re.escape(task_separator)}"
        rf"{task_id:03d}"
        rf"{re.escape(sample_separator)}\d+"
        rf"{re.escape(file_extension)}$"
    )
