from __future__ import annotations

import numpy as np

from cobrapy_fork import Model
from scripts.stoichiometric_independent_choice.unionize_task_results import (
    InitialUnionizedResults,
)
from scripts.stoichiometric_independent_choice.utils.model_helpers import (
    create_cobra_model_from_np_stoichiometric_matrix,
    create_np_stoichiometric_matrix_from_model,
)


def get_linked_reactions_toy_model() -> tuple[Model, InitialUnionizedResults]:

    _description = str(
        """
        This toy model is designed to ensure that EFM support-based module discovery
        can identify modules that contain the following structure:

        rxn 1 and 2 are both reactions that utilise A and B, one producing C and the other
        producing D. B is created either through rxn 3 or rxn 4 from bb. 
        Rxn 5 is linked to 2 as it converts C to D. Rxn 6 and 7 move D into E, but 
        7 requires metabolite B, while 6 doesn't

        The total task is A -> E, with 10 ways of doing so:
        rxn 1 + rxn 5 + rxn 3 + rxn 6
        rxn 1 + rxn 5 + rxn 4 + rxn 6
        rxn 2 + rxn 3 + rxn 6
        rxn 2 + rxn 4 + rxn 6
        rxn 1 + rxn 5 + 2rxn 3 + rxn 7
        rxn 1 + rxn 5 + 2rxn 4 + rxn 7
        rxn 2 + 2rxn 3 + rxn 7
        rxn 2 + 2rxn 4 + rxn 7

        This means that the module output should be:

        Hierarchy for module: R1_R2_R3_R4
            ├── R1 + R5
                common: R1
                ├── R3.split_r1
                    common: R3
                ├── R4.split_r1
                    common: R4
            ├── R2
                common: R2
                ├── R3.split_r2
                    common: R3
                ├── R4.split_r2
                    common: R4

        Hierarchy for module: R3_R4_R6_R7
            ├── R6
                common: R6
            ├── R7
                common: R7
                ├── R3.split_r7
                    common: R3
                ├── R4.split_r7
                    common: R4
        """
    )
    V = np.array(
        [
            # 1  2 3  4  5  6  7 EX_A EX_E
            [1, 0, 1, 0, 1, 1, 0, 1, 1],
            [1, 0, 0, 1, 1, 1, 0, 1, 1],
            [0, 1, 1, 0, 0, 1, 0, 1, 1],
            [0, 1, 0, 1, 0, 1, 0, 1, 1],
            [1, 0, 2, 0, 1, 0, 1, 1, 1],
            [1, 0, 0, 2, 1, 0, 1, 1, 1],
            [0, 1, 2, 0, 0, 0, 1, 1, 1],
            [0, 1, 0, 2, 0, 0, 1, 1, 1],
        ],
        dtype=float,
    )

    stoichiometry = np.array(
        [
            # 1  2  3  4  5  6  7  EX_A EX_E
            [-1, -1, 0, 0, 0, 0, 0, 1, 0],  # A
            [-1, -1, 1, 1, 0, 0, -1, 0, 0],  # B
            [1, 0, 0, 0, -1, 0, 0, 0, 0],  # C
            [0, 1, 0, 0, 1, -1, -1, 0, 0],  # D
            [0, 0, 0, 0, 0, 1, 1, 0, -1],  # E
            [1, 1, -1, -1, 0, 0, 1, 0, 0],  # bb
        ],
        dtype=float,
    )

    reaction_ids = [f"R{i + 1}" for i in range(V.shape[1])]
    reaction_ids[-2] = "EX_A"
    reaction_ids[-1] = "EX_E"
    metabolite_ids = ["A", "B", "C", "D", "E", "bb"]
    cobra_model = create_cobra_model_from_np_stoichiometric_matrix(
        stoichiometry, reaction_ids, metabolite_ids
    )
    stoichiometry = create_np_stoichiometric_matrix_from_model(cobra_model)

    unionized_results = InitialUnionizedResults(
        task_id="synthetic_choice_network",
        samples_in_union=list(range(V.shape[0])),
        number_of_samples_in_union=V.shape[0],
        input_output_flux_vector=[
            ("EX_A", 1.0),
            ("EX_E", 1.0),
        ],
        original_unionized_stoichiometric_matrix={
            reaction_ids[j]: {
                metabolite_ids[i]: stoichiometry[i, j] for i in range(stoichiometry.shape[0])
            }
            for j in range(stoichiometry.shape[1])
        },
        amount_of_unique_flux_vector_sets=V.shape[0],
        samples_per_flux_vector_set={i: [i] for i in range(V.shape[0])},
        amount_of_samples_per_flux_vector_set={i: 1 for i in range(V.shape[0])},
        representative_sample_per_flux_vector_set={i: i for i in range(V.shape[0])},
        original_unique_flux_vector_sets={
            i: {reaction_ids[j]: V[i, j] for j in range(V.shape[1])}
            for i in range(V.shape[0])
        },
    )
    return (cobra_model, unionized_results)


if __name__ == "__main__":
    model, unionized_results = get_linked_reactions_toy_model()
    print(model.summary())
    print(unionized_results)
