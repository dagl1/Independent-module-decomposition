import numpy as np

from cobrapy_fork import Metabolite, Model, Reaction


def create_stoichiometric_matrix_from_reactions(
    reactions: list[Reaction],
) -> dict[str, dict[str, float]]:
    stoichiometric_matrix = {}
    for rxn in reactions:
        for met, coeff in rxn.metabolites.items():
            if rxn.id not in stoichiometric_matrix:
                stoichiometric_matrix[rxn.id] = {}
            stoichiometric_matrix[rxn.id][met.id] = coeff
    return stoichiometric_matrix


def create_cobra_model(
    reactions: set[Reaction],
    input_output_flux_vector,
):
    model = Model("unionized_model")
    fixed_fluxes = dict(input_output_flux_vector)

    for rxn in reactions:
        new_rxn = rxn.copy()

        if new_rxn.id in fixed_fluxes:
            flux = fixed_fluxes[new_rxn.id]
            new_rxn.lower_bound = flux
            new_rxn.upper_bound = flux

        model.add_reactions([new_rxn])

    return model


def create_cobra_model_from_np_stoichiometric_matrix(
    stoichiometry: np.ndarray,
    reaction_ids: list[str],
    metabolite_ids: list[str],
) -> Model:
    """
    Create a cobrapy model from a stoichiometric matrix.

    Parameters
    ----------
    stoichiometry
        Stoichiometric matrix with shape
        (n_metabolites, n_reactions).
    reaction_ids
        Reaction IDs corresponding to the columns.
    metabolite_ids
        Metabolite IDs corresponding to the rows.

    Returns
    -------
    cobra.Model
        A cobrapy model containing the supplied reactions and metabolites.
    """
    assert stoichiometry.shape[0] == len(metabolite_ids)
    assert stoichiometry.shape[1] == len(reaction_ids)

    model = Model("stoichiometric_model")

    # Add metabolites
    metabolites = {}
    for met_id in metabolite_ids:
        met = Metabolite(met_id)
        metabolites[met_id] = met
        model.add_metabolites([met])

    # Add reactions
    for j, rxn_id in enumerate(reaction_ids):
        reaction = Reaction(rxn_id)
        reaction.lower_bound = 0.0
        reaction.upper_bound = 1000.0

        reaction_stoichiometry = {}

        for i, met_id in enumerate(metabolite_ids):
            coeff = float(stoichiometry[i, j])

            # Skip zero coefficients
            if coeff != 0.0:
                reaction_stoichiometry[metabolites[met_id]] = coeff

        reaction.add_metabolites(reaction_stoichiometry)
        model.add_reactions([reaction])

    return model


def create_np_stoichiometric_matrix_from_model(model: Model) -> np.ndarray:
    """
    Creates a numpy array-based stoichiometric matrix from a cobrapy model.
    """
    num_metabolites = len(model.metabolites)
    num_reactions = len(model.reactions)
    stoichiometry = np.zeros((num_metabolites, num_reactions))

    for j, reaction in enumerate(model.reactions):
        for metabolite, coeff in reaction.metabolites.items():
            i = model.metabolites.index(metabolite)
            stoichiometry[i, j] = coeff

    return stoichiometry
