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


def get_simple_toy_model() -> tuple[Model, InitialUnionizedResults]:

    V = np.array(
        [
            # 1 2  3  4  5  6  7  8  9 10 11 12 13 14 EX_A EX_Z
            [1, 1, 0, 1, 0, 2, 0, 1, 0, 0, 1, 1, 0, 0, 1, 1],  #
            [1, 1, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1],  #
            [0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1],  #
            [0, 0, 1, 0, 1, 0, 2, 1, 0, 0, 1, 1, 0, 0, 1, 1],  #
            [1, 1, 0, 1, 0, 2, 0, 0, 0, 1, 1, 1, 0, 0, 1, 1],  #
            [1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1],  #
            [0, 0, 1, 1, 0, 1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1],  #
            [0, 0, 1, 0, 1, 0, 2, 0, 0, 1, 1, 1, 0, 0, 1, 1],  #
            [1, 1, 0, 1, 0, 2, 0, 0, 1, 0, 1, 1, 0, 0, 1, 1],  #
            [1, 1, 0, 0, 1, 1, 1, 0, 1, 0, 1, 1, 0, 0, 1, 1],  #
            [0, 0, 1, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0, 0, 1, 1],  #
            [0, 0, 1, 0, 1, 0, 2, 0, 1, 0, 1, 1, 0, 0, 1, 1],  #
            [1, 1, 0, 1, 0, 2, 0, 1, 0, 0, 1, 0, 1, 0, 1, 1],  #
            [1, 1, 0, 0, 1, 1, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1],  #
            [0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1],  #
            [0, 0, 1, 0, 1, 0, 2, 1, 0, 0, 1, 0, 1, 0, 1, 1],  #
            [1, 1, 0, 1, 0, 2, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1],  #
            [1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1, 0, 1, 0, 1, 1],  #
            [0, 0, 1, 1, 0, 1, 1, 0, 0, 1, 1, 0, 1, 0, 1, 1],  #
            [0, 0, 1, 0, 1, 0, 2, 0, 0, 1, 1, 0, 1, 0, 1, 1],  #
            [1, 1, 0, 1, 0, 2, 0, 0, 1, 0, 1, 0, 1, 0, 1, 1],  #
            [1, 1, 0, 0, 1, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 1],  #
            [0, 0, 1, 1, 0, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 1],  #
            [0, 0, 1, 0, 1, 0, 2, 0, 1, 0, 1, 0, 1, 0, 1, 1],  #
            # ---------------------------------------------------
            [1, 1, 0, 1, 0, 2, 0, 1, 0, 0, 0, 0, 0, 1, 1, 1],  #
            [1, 1, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 1, 1],  #
            [0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 1, 1, 1],  #
            [0, 0, 1, 0, 1, 0, 2, 1, 0, 0, 0, 0, 0, 1, 1, 1],  #
            [1, 1, 0, 1, 0, 2, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1],  #
            [1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1],  #
            [0, 0, 1, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1],  #
            [0, 0, 1, 0, 1, 0, 2, 0, 0, 1, 0, 0, 0, 1, 1, 1],  #
            [1, 1, 0, 1, 0, 2, 0, 0, 1, 0, 0, 0, 0, 1, 1, 1],  #
            [1, 1, 0, 0, 1, 1, 1, 0, 1, 0, 0, 0, 0, 1, 1, 1],  #
            [0, 0, 1, 1, 0, 1, 1, 0, 1, 0, 0, 0, 0, 1, 1, 1],  #
            [0, 0, 1, 0, 1, 0, 2, 0, 1, 0, 0, 0, 0, 1, 1, 1],  #
        ],
        dtype=float,
    )
    _description = str(
        """
        These represent normalized EFMs for a toy metabolic network with 13 reactions and
        11 metabolites. The reactions are as follows:
        --------------------------
        R1: B -> C
        R2: A + G -> B + gg
        ------------- Choice
        R3: A + H -> C + hh
        --------------------------
        R4: C + G -> D + gg
        ------------- Choice
        R5: C + H -> D + hh
        --------------------------
        R6: gg -> G
        R7: hh -> H
        --------------------------
        R8: D -> E
        ------------- Choice
        R9: D -> E
        ------------- Choice
        R10: D -> E
        --------------------------
        R11: E -> F
        R12: F -> Z
        ------------- Choice
        R11: E -> F (duplicate)
        R13: F -> Z
        ------------- Choice
        R14: E -> Z
        --------------------------

        This mean that R1 and 2 always occur together and R1+R2 are exlusive with R3
        R4 and R5 are exclusive with each other.
        Both R2 and R4 utilise G which is produced by R6,
        and both R3 and R5 utilise H which is produced by R7.
        R8, R9, and R10 are exclusive with each other
        and R11 always is together with R12 and 13 being exclusive with each other
        or alternatively R14 is used instead of R11+R12 or R11+R13.

        Our output should thus be:
        module_1:
            -> Choices locked together: ['R1', 'R2' 'R5.split_by_R2']
            -> Choices locked together: ['R3', 'R6.split_by_R3']
        module_2:
            -> Choices locked together: ['R4', 'R5.split_by_R4']
            -> Choices locked together: ['R5', 'R6.split_by_R5']
        module_3:
            -> Choices locked together: ['R8']
            -> Choices locked together: ['R9']
            -> Choices locked together: ['R10']
        module_4:
            -> Choices locked together: ['R11', 'R12']
            -> Choices locked together: ['R11', 'R13']
            -> Choices locked together: ['R14']
    """
    )

    stoichiometry = np.array(
        [
            # R1 2  r3 r4 r5 r6 r7 r8 r9 10 11 12 13 14 EX_A EX_Z
            # A
            [0, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
            # B
            [-1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            # C
            [1, 0, 1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            # D
            [0, 0, 0, 1, 1, 0, 0, -1, -1, -1, 0, 0, 0, 0, 0, 0],
            # E
            [0, 0, 0, 0, 0, 0, 0, 1, 1, 1, -1, 0, 0, -1, 0, 0],
            # F
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, -1, -1, 0, 0, 0],
            # Z END
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, -1],
            # G
            [0, -1, 0, -1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            # H
            [0, 0, -1, 0, -1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            # gg
            [0, 1, 0, 1, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            # hh
            [0, 0, 1, 0, 1, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        ],
        dtype=float,
    )

    reaction_ids = [f"R{i + 1}" for i in range(V.shape[1])]
    reaction_ids[-2] = "EX_A"
    reaction_ids[-1] = "EX_Z"
    metabolite_ids = ["A", "B", "C", "D", "E", "F", "Z", "G", "H", "gg", "hh"]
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
            ("EX_Z", 1.0),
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
    model, unionized_results = get_simple_toy_model()
    print(model.summary())
    print(unionized_results)
