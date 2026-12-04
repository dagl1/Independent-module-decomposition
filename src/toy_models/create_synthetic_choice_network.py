"""Build and run synthetic end-to-end choice decomposition network.

Generated: validation needed
"""

from __future__ import annotations

from pathlib import Path
from typing import cast

import numpy as np

from cobrapy_fork import Metabolite, Model, Reaction
from cobrapy_fork.io.json import load_json_model, save_json_model
from scripts.stoichiometric_independent_choice.unionize_task_results import (
    InitialUnionizedResults,
)
from scripts.stoichiometric_independent_choice.utils.model_helpers import (
    create_np_stoichiometric_matrix_from_model,
)


def _add_simple_reaction(
    model: Model,
    reaction_id: str,
    source_metabolite_id: str | list[str],
    destination_metabolite_id: str | list[str],
) -> None:
    """Add single irreversible reaction between two metabolites.

    Args:
        model (Model): Model receiving reaction.
        reaction_id (str): Reaction identifier.
        source_metabolite_id (str | list[str]): Substrate metabolite ID(s).
        destination_metabolite_id (str | list[str]): Product metabolite ID(s).

    Returns:
        None: Function mutates model in-place.

    Raises:
        KeyError: If metabolite IDs are missing from model.
    """
    if isinstance(source_metabolite_id, str):
        source_metabolite_id = [source_metabolite_id]
    if isinstance(destination_metabolite_id, str):
        destination_metabolite_id = [destination_metabolite_id]

    source_metabolites = [
        model.metabolites.get_by_id(met_id) for met_id in source_metabolite_id
    ]
    # cast
    source_metabolites = cast(list[Metabolite], source_metabolites)
    destination_metabolites = [
        model.metabolites.get_by_id(met_id) for met_id in destination_metabolite_id
    ]
    # cast
    destination_metabolites = cast(list[Metabolite], destination_metabolites)

    source_metabolite_dict = {met: -1.0 for met in source_metabolites}
    destination_metabolite_dict = {met: 1.0 for met in destination_metabolites}

    reaction = Reaction(id=reaction_id)
    reaction.lower_bound = 0.0
    reaction.upper_bound = 1000.0

    reaction.add_metabolites({**source_metabolite_dict, **destination_metabolite_dict})

    model.add_reactions([reaction])


def _add_exchange_reaction(model: Model, metabolite_id: str, direction: str) -> None:
    """Add exchange reaction for a metabolite.

    Generated: validation needed

    Args:
        model (Model): Model receiving exchange reaction.
        metabolite_id (str): Metabolite ID for exchange.
        direction (str): Direction of exchange, either "in" or "out".

    Returns:
        None: Function mutates model in-place.

    Raises:
        ValueError: If direction is not "in" or "out".
        KeyError: If metabolite ID is missing from model.

    Modifies:
        model.reactions: Adds new exchange reaction with stoichiometry.
    """
    if direction not in ("in", "out"):
        raise ValueError(f"Invalid direction '{direction}', must be 'in' or 'out'.")

    exchange_reaction_id = f"EX_{metabolite_id}"
    exchange_reaction = Reaction(id=exchange_reaction_id)
    model.add_reactions([exchange_reaction])

    stoichiometry = 1.0 if direction == "in" else -1.0
    metabolites_to_add = {model.metabolites.get_by_id(metabolite_id): stoichiometry}

    # cast
    metabolites_to_add = cast(dict[Metabolite, float], metabolites_to_add)

    exchange_reaction.add_metabolites(metabolites_to_add)


def get_synthetic_model(
    synthetic_choice_network_model_path,
) -> tuple[Model, InitialUnionizedResults]:

    model = load_json_model(synthetic_choice_network_model_path)
    reaction_ids = [r.id for r in model.reactions]
    metabolite_ids = [m.id for m in model.metabolites]
    stoichiometry = create_np_stoichiometric_matrix_from_model(model)
    _expected_output = """
        Our output should thus be:

        module_1: (net stoichiometry: A -> D)
            -> Choices locked together: ['R2', 'R3']
            -> Choices locked together: ['R5', 'R6']
            -> Choices locked together: ['R5', 'R7']
            Hierarchy module 1:
                base: R2 or rest
                    rest(common R5): R6 or R7
        module_2: (net stoichiometry: G -> N)
            -> Choices locked together: ['R21', 'R22', 'R23']
            -> Choices locked together: ['R11', 'R12', 'R13', 'R14']
            -> Choices locked together: ['R11', 'R12', 'R25', 'R18', 'R19']
            -> Choices locked together: ['R11', 'R12', 'R25', 'R18', 'R20']
            -> Choices locked together: ['R11', 'R24', 'R17', 'R18', 'R19']
            -> Choices locked together: ['R11', 'R24', 'R17', 'R18', 'R20']
            -> Choices locked together: ['R15', 'R17', 'R18', 'R19']
            -> Choices locked together: ['R15', 'R17', 'R18', 'R20']
            -> Choices locked together: ['R16', 'R17', 'R18', 'R19']
            -> Choices locked together: ['R16', 'R17', 'R18', 'R20']
            Hierarchy module 2:
                base: R21 or rest
                    rest: R13+R14 or rest
                        rest: R25 or R24 or R15 or R16
                        R25: R18+R19 or R18+R20
                        R24: R17+R18+R19 or R17+R18+R20
                        R15: R17+R18+R19 or R17+R18+R20
                        R16: R17+R18+R19 or R17+R18+R20
        """
    flux_vectors = [
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
    ]
    flux_vectors = np.array(flux_vectors, dtype=float)

    unionized_results = InitialUnionizedResults(
        task_id="synthetic_choice_network",
        samples_in_union=list(range(stoichiometry.shape[0])),
        number_of_samples_in_union=stoichiometry.shape[0],
        input_output_flux_vector=[
            ("EX_A", 1.0),
            ("EX_N", 1.0),
        ],
        original_unionized_stoichiometric_matrix={
            reaction_ids[j]: {
                metabolite_ids[i]: stoichiometry[i, j] for i in range(stoichiometry.shape[0])
            }
            for j in range(stoichiometry.shape[1])
        },
        amount_of_unique_flux_vector_sets=3 * 10,
        samples_per_flux_vector_set={i: [i] for i in range(flux_vectors.shape[0])},
        amount_of_samples_per_flux_vector_set={i: 1 for i in range(flux_vectors.shape[0])},
        representative_sample_per_flux_vector_set={
            i: i for i in range(stoichiometry.shape[0])
        },
        original_unique_flux_vector_sets={
            i: {reaction_ids[j]: flux_vectors[i, j] for j in range(flux_vectors.shape[1])}
            for i in range(flux_vectors.shape[0])
        },
    )
    return (model, unionized_results)


def build_union_reference_model(union_task_name: str) -> Model:
    """Build union reference model containing all synthetic reactions.

    Generated: validation needed

    Args:
        union_task_name (str): Name of the union task for model identification.

    Returns:
        Model: Reference model containing full synthetic graph.
    """
    model = Model(id_or_model=union_task_name)
    metabolite_ids = [
        "A",
        "B",
        "C",
        "D",
        "E",
        "F",
        "G",
        "H",
        "I",
        "J",
        "K",
        "L",
        "M",
        "N",
        "O",
        "P",
    ]
    model.add_metabolites([Metabolite(id=metabolite_id) for metabolite_id in metabolite_ids])

    edges: list[tuple[str, str, str]] = [
        # constants are R1, R4, R8
        ("r1", "A", "B"),
        ("r2", "B", "C"),
        ("r3", "C", "D"),
        ("r5", "B", "E"),
        ("r6", "E", "D"),
        ("r7", "E", "D"),
        ("r4", "D", "F"),
        ("r8", "F", "G"),
        ("r11", "G", "H"),
        ("r12", "H", "I"),
        ("r13", "I", "J"),
        ("r14", "J", "N"),
        ("r21", "G", "O"),
        ("r22", "O", "P"),
        ("r23", "P", "N"),
        ("r15", "G", "K"),
        ("r16", "G", "K"),
        ("r17", "K", "L"),
        ("r18", "L", "M"),
        ("r24", "H", "L"),
        ("r25", "I", "M"),
        ("r19", "M", "N"),
        ("r20", "M", "N"),
    ]
    for reaction_id, source_metabolite_id, destination_metabolite_id in edges:
        _add_simple_reaction(
            model,
            reaction_id,
            source_metabolite_id,
            destination_metabolite_id,
        )
    # add exchange reactions for A (in) and N (out)
    _add_exchange_reaction(model, "A", "in")
    _add_exchange_reaction(model, "N", "out")
    _ = """

    Our output should thus be:
    module_1: (net stoichiometry: A -> D)
        -> Choices locked together: ['R2', 'R3']
        -> Choices locked together: ['R5', 'R6']
        -> Choices locked together: ['R5', 'R7']
    module_2: (net stoichiometry: G -> N)
        -> Choices locked together: ['R21', 'R22', 'R23']
        -> Choices locked together: ['R11', 'R12', 'R13', 'R14']
        -> Choices locked together: ['R11', 'R12',  'R25', 'R18', 'R19']
        -> Choices locked together: ['R11', 'R12',  'R25', 'R18', 'R20']
        -> Choices locked together: ['R11', 'R24',  'R17', 'R18', 'R19']
        -> Choices locked together: ['R11', 'R24',  'R17', 'R18', 'R20']
        -> Choices locked together: ['R15', 'R17',  'R18', 'R19']
        -> Choices locked together: ['R15', 'R17',  'R18', 'R20']
        -> Choices locked together: ['R16', 'R17',  'R18', 'R19']
        -> Choices locked together: ['R16', 'R17',  'R18', 'R20']

            """
    return model


def build_sample_model(
    union_reference_model: Model,
    route_reactions: list[str],
    sample_id: int,
) -> Model:
    """Build single sample model from selected route reactions.

    Generated: validation needed

    Args:
        union_reference_model (Model): Source model containing all reactions.
        route_reactions (list[str]): Reaction IDs to copy into sample model.
        sample_id (int): Numeric sample identifier.

    Returns:
        Model: Sample model containing route reactions.
    """
    sample_model = Model(id_or_model=f"model_task_{sample_id:03d}")
    for reaction_id in route_reactions:
        reaction_object = union_reference_model.reactions.get_by_id(reaction_id)
        # cast
        reaction_object = cast(Reaction, reaction_object)

        sample_model.add_reactions([reaction_object.copy()])
    return sample_model


if __name__ == "__main__":
    output_dir = Path("/home/p70088775/git/SWAPAM/data/analysis_demo/")
    output_dir.mkdir(parents=True, exist_ok=True)

    union_model_name = "synthetic_choice_network_union_model"
    union_dir = output_dir / union_model_name
    union_dir.mkdir(parents=True, exist_ok=True)

    union_model = build_union_reference_model("synthetic_choice_network_union_model")

    sample_models = [
        # sample models are built from the union model
        # and so shoudl always be a subset of the union model
        # using a choice per module
        # first do all module 2 choices using the R2 R3 route
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r2", "r3", "r4", "r8", "r11", "r12", "r13", "r14"],
            sample_id=1,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r2", "r3", "r4", "r8", "r21", "r22", "r23"],
            sample_id=2,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r2", "r3", "r4", "r8", "r11", "r12", "r25", "r18", "r19"],
            sample_id=3,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r2", "r3", "r4", "r8", "r11", "r12", "r25", "r18", "r20"],
            sample_id=4,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r2", "r3", "r4", "r8", "r11", "r24", "r17", "r18", "r19"],
            sample_id=5,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r2", "r3", "r4", "r8", "r11", "r24", "r17", "r18", "r20"],
            sample_id=6,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r2", "r3", "r4", "r8", "r15", "r17", "r18", "r19"],
            sample_id=7,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r2", "r3", "r4", "r8", "r15", "r17", "r18", "r20"],
            sample_id=8,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r2", "r3", "r4", "r8", "r16", "r17", "r18", "r19"],
            sample_id=9,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r2", "r3", "r4", "r8", "r16", "r17", "r18", "r20"],
            sample_id=10,
        ),
        # now we do the same but using the R5 R6 route
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r6", "r4", "r8", "r11", "r12", "r13", "r14"],
            sample_id=11,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r6", "r4", "r8", "r21", "r22", "r23"],
            sample_id=12,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r6", "r4", "r8", "r11", "r12", "r25", "r18", "r19"],
            sample_id=13,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r6", "r4", "r8", "r11", "r12", "r25", "r18", "r20"],
            sample_id=14,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r6", "r4", "r8", "r11", "r24", "r17", "r18", "r19"],
            sample_id=15,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r6", "r4", "r8", "r11", "r24", "r17", "r18", "r20"],
            sample_id=16,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r6", "r4", "r8", "r15", "r17", "r18", "r19"],
            sample_id=17,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r6", "r4", "r8", "r15", "r17", "r18", "r20"],
            sample_id=18,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r6", "r4", "r8", "r16", "r17", "r18", "r19"],
            sample_id=19,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r6", "r4", "r8", "r16", "r17", "r18", "r20"],
            sample_id=20,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r7", "r4", "r8", "r11", "r12", "r13", "r14"],
            sample_id=21,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r7", "r4", "r8", "r21", "r22", "r23"],
            sample_id=22,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r7", "r4", "r8", "r11", "r12", "r25", "r18", "r19"],
            sample_id=23,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r7", "r4", "r8", "r11", "r12", "r25", "r18", "r20"],
            sample_id=24,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r7", "r4", "r8", "r11", "r24", "r17", "r18", "r19"],
            sample_id=25,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r7", "r4", "r8", "r11", "r24", "r17", "r18", "r20"],
            sample_id=26,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r7", "r4", "r8", "r15", "r17", "r18", "r19"],
            sample_id=27,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r7", "r4", "r8", "r15", "r17", "r18", "r20"],
            sample_id=28,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r7", "r4", "r8", "r16", "r17", "r18", "r19"],
            sample_id=29,
        ),
        build_sample_model(
            union_reference_model=union_model,
            route_reactions=["r1", "r5", "r7", "r4", "r8", "r16", "r17", "r18", "r20"],
            sample_id=30,
        ),
    ]
    flux_vectors = [
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
    ]

    # Save union model
    save_json_model(union_model, union_dir / f"{union_model_name}.json")

    # Save sample models
    for sample_model in sample_models:
        save_json_model(
            sample_model,
            union_dir / f"{sample_model.id}.json",
        )

    (model, unionized_results) = get_synthetic_model(
        synthetic_choice_network_model_path=union_dir / f"{union_model_name}.json"
    )
