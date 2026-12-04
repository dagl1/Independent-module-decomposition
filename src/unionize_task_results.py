r"""
Full explanation of a single input_output flux vector decomposition.
Get the original unionized stoichiometric matrix and vector sets
if any reaction has a different flux in any of the samples,
then we split it into its lowest common denominator, but also check the connecting reactions
if any of those also appear to have different fluxes, we need to split those too. After
splitting and subsequent linking of each split reaction to the others using an ILP, we can
identify core_reactions as those that among all flux vectors have the same flux value.
Removing these, from both the vectors and stoichiometric matrix, we can now identify
core modules among these the remaining.
By lumping the linked split reactions into single lumped reactions
n the stoichiometric matrix, and performing another reordering based on binary clustering,
we can now scan (rolling window of size reactions-1)
the matrix to find sets of reactions that when multiplied with each flux vector individually
produce the same net stoichiometry. If we can't find any with the current rolling window size
we reduce it and check again. Once we have found a module, we know that the remaining
module(s) are also a module (full independent from one another). A module might contain
smaller modules though, and so we continue scanning each module until we can't find any more
modules. A full vector is always describable as a combination of the modules + core reactions.
While the pre-clustering should make it likely that we find modules, it is not guaranteed.
So after reducing the rolling window size to 1, we increase it back to len(rxn) -1 but
now check all combinations of that size. We then continue reducing the size and checking
all combinations until we find a module. As modules are unique [# TODO:DOUBLE CHECK if this
                                                                assumption is correct], we
do not need recheck across previously found modules with this combinatorial expansion,
which is also the reason why we do the likely candidate ones first.
If no modules were found at all, then we know that of this size, the only module is the full
vector of variable reactions.

From here we apply a slightly different recursive algorithm, where we dive into each module
and consider it as the full new network (ignoring all other reactions in other modules). At
this point we now want to find which modules could be created if we only take a subset of
samples. For instance it might be the case that a module consists of rxn 1, 2, 3
whic his equiavelent to 4, 5, 6 but also to 4, 5, 7. The top level module isn't further
splittable, but after removing the vectors with rxn 1, 2, 3. We can now do the module
walking again and find that, 4 and 5 are core, and the module is now 6 and 7.
We can then re_name the top level result to be: 1,2,3 or module(4,5)
where module 4,5 is described as 6 or 7. We apply the same to 6 and 7 but here they
are not further decomposable into modules. We do this process for all top level modules, and
recursively for all other modules we find.
If for the non-top-level modules (6 or 7) we find that the majority is using 6,
then we might, as an optional choice, allow to, at the level above the module, describe
it solely as 1,2,3 or 4,5,6, which then might cover 80% of all samples, and the remaining 20%
are described as 4,5,7. This is a choice that can be made by the user,
and we can calculate the percentage of missing, values.

Eventually this leaves us with a full decomposition where each original flux vector is
described as a combination of core reactions + a choice for each module. Each module
is described by the net stoichiometry of a single choice, with all choices being the same
stoichiometry. A choice might be further splittable, and one can calculate how deep to go
to get N% of all vectors as non splittable choices. It could for instance be that only
1% of all vectors were using 4,5,6 or 4,5,7, in this case we might only want to describe the
samples through the top level choice, as adding the additional modules would only describe
a small fraction of the samples. For statistical inference it might be better to
consider both 4,5,6 and 4,5,7 as the same choice, when observing from the level above it.
For instance if
123 (70% of samples) and 4,5,6 (25% of samples), and 4,5,7 (5% of samples),
then we might do fishers or other such tests as:
    Sample type:     Module 1:
    123              1
    456              2
    457              2

even though 4,5,6 and 4,5,7 are different choices, they are the same choice from the level
above. This way, in contrast to choosing just the most common choice for any branching
module, we can still analyse all samples.

If instead it is:
123 (10% of samples) and 4,5,6 (55% of samples), and 4,5,7 (35% of samples),
then we cannot consider 4,5,6 and 4,5,7 as the same choice from the level above.
    Sample type:     Module 1:
    123              1
    456              2
    457              3

Or instead the researcher might apply some type of nested test, checking if specific sample
groups have more than the expected amount of samples in a specific module or submodule.


For additional analysis we can also assign the expression values back to these modules,
and see where most deviation is, compared to the total objective, specifically this
is a good setup for a regression model, or some other analysis we can further develop that
attempts to assign which modules' choices are most impactful (this is somewhat different).
[As of now, I am unsure if the 2 suggested points above are different.]



We then add together such that if rxn_1 with output metabolites B + C has variable fluxes.
and we find that rxn_2 which consumes B has variable fluxes, then we need to find the lowest
common denominator of rxn_1 and rxn_2
and ensure that rxn_1 is split into n reactions . This n = the amount of single-flux linked
reactions + the amount of split reactions in the variable-flux linked reactions.



If rxn_1 is linked to rxn_2 and rxn_2 is linked to rxn_3, 4, and 5. where rxn_5 has two flux
values (thus is variable), and the min/max capacities are (0,4), (0,4), (0,1), (0,1), (0,2)
then rxn_1 should have 4 binary reactions to meet its own capacity (given step_size of 1 or
                                                                    lowest common denominator
                                                                    of 1, 2, 3, 4 = 1)
rxn_2 should have 4 binary reactions to meet its own capacity (given step_size of 1) and
because it is linked to rxn_3, rxn_4 and rxn5, which itself is split (thus rxn_5 has 2
                                                                      binary reactions).

After the splitting, to make the next step somewhat trivial, we need to ensure that the split
reactions are linked to each other in a way that ensures that any flux vector can be
described
by a combination of the split reactions. We formulate this as an ILP later but in short:

At this stage the reactions have only been expanded into binary components;
no correspondence has
yet been established between the binary copies of different reactions.
The next objective is to
assign these binary reactions such that every observed flux vector can be
represented exactly.

This assignment is performed by establishing a one-to-one correspondence between binary
reactions
of connected reactions. Each binary reaction may connect to at most one binary reaction of
directly connected reaction, but a binary reaction may simultaneously correspond to binary
reactions of multiple neighboring reactions. Consequently, every binary reaction belongs to a
connected equivalence class spanning the reaction network

The assignment must satisfy two conditions:

Flux preservation. For every original reaction and every observed flux vector, the sum of the
active binary reactions equals the original flux value.
Consistency of correspondences. If two binary reactions are linked, they must have identical
activation states in every flux vector. Consequently, every equivalence class behaves as a
single
latent binary variable whose activity is shared across all connected reactions.

The result is a globally consistent binary decomposition of the original flux vectors, in
which
every observed flux vector can be reconstructed exactly as the sum of its active binary
reactions
while preserving all connectivity relationships imposed by the reaction network.
        Binary copies
rxn₁	rxn₁.₁, rxn₁.₂, rxn₁.₃, rxn₁.₄
rxn₂	rxn₂.₁, rxn₂.₂, rxn₂.₃, rxn₂.₄
rxn₃	rxn₃.₁
rxn₄	rxn₄.₁
rxn₅	rxn₅.₁, rxn₅.₂

Suppose two observed flux vectors are

Flux vector	rxn₁	rxn₂	rxn₃	rxn₄	rxn₅
A	        1	    3	    1	    1	    1
B	        2	    3	    1	    0	    2

One valid binary decomposition is

Reaction	Flux vector A	Flux vector B
rxn₁	    1 0 0 0	        1 1 0 0
rxn₂	    1 1 0 1	        1 0 1 1
rxn₃	    1	            1
rxn₄	    1	            0
rxn₅	    0 1	            1 1

A:
1,0,0,0 | 1,1,0,1 | 1 | 1 | 0,1

B:
1,1,0,0 | 1,0,1,1 | 1 | 0 | 1,1

rxn₁.₁ = rxn₂.₁ = rxn₃.₁
rxn₁.₂ = rxn₂.₄ = rxn₅.₂
rxn₂.₂ = rxn₄.₁
rxn₂.₃ = rxn₅.₁


## ILP:
The objective is to find a globally consistent assignment of binary reactions such that every
original flux vector can be reconstructed exactly while preserving all known reaction
connectivity relationships.

The optimization problem is formulated as an integer linear program (ILP). The formulation
contains two types of binary decision variables.

The first set of variables represents the activation state of every split reaction copy
for every observed flux vector:

x_{r,i,k} ∈{0,1}

where:
r is the original reaction,
i is the index of a binary copy of that reaction,
k is the observed flux vector.

A value of one indicates that binary reaction copy i of reaction r is active in flux vector k.

The second set of variables represents the correspondence between binary reactions of
connected reactions:

y_{r,i,s,j} ∈{0,1}

where r and s are connected reactions and i and j are their respective binary copies.
A value of one indicates that binary reaction r_i and and binary reaction s_j
belong to the same latent binary flux component.


### Flux reconstruction constraints

For every original reaction and every observed flux vector, the sum of its active binary
reactions must equal the original measured flux:

\[
\sum_i x_{r,i,k} = v_{r,k}
\]

where \(v_{r,k}\) is the observed flux of reaction \(r\) in flux vector \(k\).

This ensures that the binary decomposition exactly reconstructs the original flux values.

---

### One-to-one correspondence constraints

For every connected pair of reactions, binary copies must be matched consistently.

Each binary reaction copy can correspond to at most one binary copy of a directly connected
reaction:

\[
\sum_j y_{r,i,s,j} \leq 1
\]

Likewise, each binary copy of the connected reaction can have at most one corresponding
partner:

\[
\sum_i y_{r,i,s,j} \leq 1
\]

This ensures that a single binary reaction cannot represent multiple different copies of
the same connected reaction.

However, a binary reaction can correspond to copies of multiple different neighboring
reactions. For example:

\[
r_1^{(1)} = r_2^{(3)} = r_5^{(2)}
\]

is allowed because these correspondences occur across different reaction pairs.

---

### Synchronization constraints

Whenever two binary reactions are linked, they must have identical activation states in every
observed flux vector.

For every flux vector \(k\):

\[
y_{r,i,s,j}=1 \Rightarrow x_{r,i,k}=x_{s,j,k}
\]

The implication is linearized in the ILP using standard binary equality constraints.

This guarantees that linked binary reactions always activate and deactivate together,
creating a shared latent binary variable.

---

### Transitive consistency

Because binary reactions may be linked through multiple reactions,
correspondences are interpreted transitively.

For example:

\[
r_1^{(1)} = r_2^{(2)}
\]

and

\[
r_2^{(2)} = r_3^{(1)}
\]

implies:

\[
r_1^{(1)} = r_3^{(1)}
\]

Therefore, the final solution does not represent isolated pairwise matches,
but a collection of equivalence classes containing all binary reactions
that represent the same latent unit of flux.

For example:

\[
r_1^{(1)} = r_2^{(2)}
\]

and

\[
r_2^{(2)} = r_3^{(1)}
\]

implies:

\[
r_1^{(1)} = r_3^{(1)}
\]

Therefore, the final solution does not represent isolated pairwise matches,
but a collection of equivalence classes containing all binary reactions that represent
the same latent unit of flux.

## Solution interpretation

The output of the ILP is not a new flux distribution, but a decomposition map.

Each equivalence class represents one binary flux component:

\[
C_i = \{r_a^{(j)}, r_b^{(k)}, r_c^{(l)}, \ldots\}
\]

For every observed flux vector, this component is either active or inactive.
Summing all active components belonging to an original reaction reconstructs the original
reaction flux:

\[
v_{r,k} = \sum_{i \in C_r} x_{i,k}
\]

The resulting representation transforms the original integer-valued flux vectors into a set
of shared binary latent variables that preserve reaction connectivity and allow every
observed flux vector to be represented as a combination of the same underlying flux
components.
"""

import json
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Pattern, cast

from cobrapy_fork import Metabolite, Model
from cobrapy_fork import Reaction as CobraReaction
from cobrapy_fork.io.json import load_json_model, save_json_model
from scripts.stoichiometric_independent_choice.utils.IO_helpers import (
    find_all_files_of_task,
    get_file_pattern,
)
from scripts.stoichiometric_independent_choice.utils.model_helpers import (
    create_stoichiometric_matrix_from_reactions,
    create_cobra_model,
)


@dataclass
class SampleSpecificResults:
    sample_id: int
    task_id: int
    reactions: list[CobraReaction]
    metabolites: list[Metabolite]
    stoichiometric_matrix: dict


@dataclass
class InitialUnionizedResults:
    task_id: str
    samples_in_union: list[int]
    number_of_samples_in_union: int
    input_output_flux_vector: list[tuple[str, float]]

    original_unionized_stoichiometric_matrix: dict[
        str, dict[str, float]
    ]  # contains all reactions from
    # all samples in the union
    amount_of_unique_flux_vector_sets: int
    samples_per_flux_vector_set: dict[int, list[int]]
    amount_of_samples_per_flux_vector_set: dict[int, int]
    representative_sample_per_flux_vector_set: dict[int, int]

    original_unique_flux_vector_sets: dict[
        int, dict[str, float]
    ]  # same size as original unionized matrix rxns

    def _validate_individual_flux_vectors_yield_same_net_stoichiometry(self) -> None:
        """
        Validates that all individual flux vectors yield the same net
        stoichiometry when multiplied""
        """
        net_stoichiometry_set = set()
        for flux_vector in self.original_unique_flux_vector_sets.values():
            net_stoichiometry = multiply_stoichiometric_matrix_with_flux_vector(
                self.original_unionized_stoichiometric_matrix, flux_vector
            )
            net_stoichiometry_tuple = tuple(sorted(net_stoichiometry.items()))
            net_stoichiometry_set.add(net_stoichiometry_tuple)

        if len(net_stoichiometry_set) > 1:
            different_net_stoichiometries = [
                dict(stoichiometry) for stoichiometry in net_stoichiometry_set
            ]
            difference_per_metabolite_between_first_two = {
                metabolite: different_net_stoichiometries[0].get(metabolite, 0)
                - different_net_stoichiometries[1].get(metabolite, 0)
                for metabolite in set(different_net_stoichiometries[0].keys()).union(
                    different_net_stoichiometries[1].keys()
                )
            }

            raise ValueError(
                f"Not all individual flux vectors yield the same net stoichiometry. "
                f"amount of different net stoichiometries:"
                f"{len(different_net_stoichiometries)}. "
                f"difference per metabolite between first two:"
                f" {difference_per_metabolite_between_first_two}"
            )

    def _validate_sum_samples_equals_union(self) -> None:
        """
        Validates that the sum of samples per flux vector set equals
        the number of samples in union.
        """
        total_samples = sum(self.amount_of_samples_per_flux_vector_set.values())
        if total_samples != self.number_of_samples_in_union:
            raise ValueError(
                f"Sum of samples per flux vector set ({total_samples}) does not equal "
                f"number of samples in union ({self.number_of_samples_in_union})."
            )


def extract_sample_specific_results(
    file_path: Path, base_model: Model
) -> SampleSpecificResults:
    if not file_path.is_file():
        raise ValueError(f"{file_path} is not a valid file.")

    with open(file_path, "r") as f:
        data = json.load(f)

    reactions = data.get("Reactions", [])
    temporary_exchange_reactions = data.get("Temporary_exchange_reactions", [])
    reaction_fluxes_list = data.get("Reaction_fluxes", [])
    temporary_exchange_fluxes = data.get("Temporary_exchange_fluxes", [])
    temp_reaction_exchange_metabolite = data.get("Temporary_exchange_metabolite_ids", [])

    all_reactions = reactions + temporary_exchange_reactions
    all_fluxes = reaction_fluxes_list + temporary_exchange_fluxes

    reaction_fluxes = {}
    reaction_expression = {}
    reaction_stoichiometries = {}
    rxns = []
    all_extracted_metabolites = set()  # Om alle unieke metaboliet-objecten bij te houden

    for idx, (reaction_id, flux) in enumerate(zip(all_reactions, all_fluxes)):
        reaction_fluxes[reaction_id] = flux

        if idx < len(reactions):
            base_rxn = base_model.reactions.get_by_id(reaction_id)
            base_rxn = cast(CobraReaction, base_rxn)

            reaction_stoichiometries[reaction_id] = {
                met.id: coeff for met, coeff in base_rxn.metabolites.items()
            }
            for met in base_rxn.metabolites:
                all_extracted_metabolites.add(met)

            reaction_expression[reaction_id] = data["Reaction_expression"][idx]

            rxn = base_rxn.copy()
            rxn.flux_added = flux  # ty: ignore [unresolved-attribute]
            rxn.expression = reaction_expression[reaction_id]  # ty: ignore [unresolved-attribute]
            rxn.is_temporary_exchange = False  # ty: ignore [unresolved-attribute]

        else:
            rxn = CobraReaction(reaction_id)

            temp_idx = idx - len(reactions)
            met_id = str(temp_reaction_exchange_metabolite[temp_idx])
            met_id_in_rxn = met_id.replace("[", "_").replace("]", "")

            if met_id_in_rxn not in reaction_id:
                raise ValueError(f"Metabolite {met_id} not found in reaction {reaction_id}.")

            if base_model.metabolites.has_id(met_id):
                met_obj = base_model.metabolites.get_by_id(met_id)
            else:
                met_obj = Metabolite(id=met_id, name=f"Temporary {met_id}")

            all_extracted_metabolites.add(met_obj)

            if "__IN" in reaction_id:
                stoichiometry = {met_obj.id: 1.0}
                metabolite_objects_dict = {met_obj: 1.0}
            elif "__OUT" in reaction_id:
                stoichiometry = {met_obj.id: -1.0}
                metabolite_objects_dict = {met_obj: -1.0}
            else:
                stoichiometry = {}
                metabolite_objects_dict = {}

            reaction_stoichiometries[reaction_id] = stoichiometry
            rxn.name = f"Temporary exchange for {met_obj.id}"
            metabolite_objects_dict = cast(dict[Metabolite, float], metabolite_objects_dict)

            if "__IN" in reaction_id:
                rxn.lower_bound = 0
                rxn.upper_bound = 1000
                rxn.add_metabolites(metabolite_objects_dict)

            elif "__OUT" in reaction_id:
                rxn.lower_bound = 0
                rxn.upper_bound = 1000
                rxn.add_metabolites(metabolite_objects_dict)

            rxn.flux_added = flux  # ty: ignore [unresolved-attribute]
            rxn.expression = 0  # ty: ignore [unresolved-attribute]
            rxn.is_temporary_exchange = True  # ty: ignore [unresolved-attribute]

        rxns.append(rxn)

    return SampleSpecificResults(
        sample_id=data.get("Sample"),
        task_id=data.get("Task"),
        reactions=rxns,
        metabolites=list(all_extracted_metabolites),  # Typofout opgelost en gevuld
        stoichiometric_matrix=reaction_stoichiometries,
    )


def check_all_tasks(
    results_dir: Path | str,
    base_model_path: Path | str,
    task_ids: list[int] | None | int = None,
    prefix: str = "results",
    sample_separator: str = "_Sample",
    task_separator: str = "_Task_",
) -> dict[int, dict[tuple[tuple[str, int | float], ...], list[int]]]:
    model = load_json_model(base_model_path)

    task_to_flux_samples = {}
    for task_id in yield_all_tasks(
        results_dir, task_ids, prefix, sample_separator, task_separator
    ):
        sample_results = get_all_sample_specific_results(
            results_dir,
            task_id,
            base_model=model,
        )
        if not sample_results:
            print(f"No results found for task {task_id} in {results_dir}")
            continue
        flux_samples = get_all_samples_with_same_input_output_flux(sample_results)
        task_to_flux_samples[task_id] = flux_samples
        if len(flux_samples) > 1:
            for _flux_vector, _sample_ids in flux_samples.items():
                print(
                    f"Task {task_id} has more than 1 input output, namely {len(flux_samples)}"
                )
                break
    return task_to_flux_samples


def yield_all_tasks(
    results_dir: Path | str,
    task_ids: list[int] | None | int = None,
    prefix: str = "results",
    sample_separator: str = "_Sample",
    task_separator: str = "_Task_",
):
    if not isinstance(results_dir, (Path, str)):
        raise ValueError(f"results_dir must be a Path or str, got {type(results_dir)}")
    elif isinstance(results_dir, Path):
        results_dir = str(results_dir)

    if isinstance(task_ids, int):
        task_ids = [task_ids]
    elif task_ids is None:
        task_ids = [
            int(match.group(1))
            for file in Path(results_dir).iterdir()
            if file.is_file()
            and file.name.startswith(prefix)
            and (
                match := re.search(
                    get_file_pattern(None, ".json", prefix, sample_separator, task_separator),
                    file.name,
                )
            )
        ]
        task_ids = list(set(task_ids))  # Remove duplicates

    for task_id in task_ids:
        yield task_id


def get_all_sample_specific_results(
    directory: Path | str,
    task_id: int,
    base_model: Model,
    file_extension: str = ".json",
    prefix: str = "results",
    sample_separator: str = "_Sample",
    task_separator: str = "_Task_",
) -> list[SampleSpecificResults]:
    if not isinstance(directory, (Path, str)):
        raise ValueError(f"directory must be a Path or str, got {type(directory)}")
    elif isinstance(directory, Path):
        directory = str(directory)

    results = []
    for file_path in find_all_files_of_task(
        directory, task_id, file_extension, prefix, sample_separator, task_separator
    ):
        sample_result = extract_sample_specific_results(file_path, base_model)
        results.append(sample_result)
    return results


def get_all_unique_flux_vectors(
    sample_results: list[SampleSpecificResults], rounding_tolerance=6
) -> tuple[dict[int, dict[str, float]], dict[int, list[int]]]:
    # given a specific input output vector, we now want to check all reactions
    # and find all unique flux vectors across all samples,
    # and which samples have the same flux vector
    # a single flux vector set is a dict of [str, float]
    # where the str is the reaction id and the float is the flux value
    flux_to_samples = defaultdict(dict)
    for sample_result in sample_results:
        flux_vector = {
            rxn.id: rxn.flux_added  # ty: ignore [unresolved-attribute]
            for rxn in sample_result.reactions
        }
        flux_vector = {
            rxn_id: round(flux, rounding_tolerance) for rxn_id, flux in flux_vector.items()
        }  # round to avoid floating point issues

        flux_tuple = tuple(sorted(flux_vector.items()))
        flux_to_samples[flux_tuple][sample_result.sample_id] = flux_vector

    unique_flux_vectors = {
        idx: flux_vector
        for idx, (_flux_tuple, sample_dict) in enumerate(flux_to_samples.items())
        for flux_vector in sample_dict.values()
    }
    samples_per_flux_vector_set = {
        idx: list(sample_dict.keys())
        for idx, (_flux_tuple, sample_dict) in enumerate(flux_to_samples.items())
    }
    return unique_flux_vectors, samples_per_flux_vector_set


def multiply_stoichiometric_matrix_with_flux_vector(
    stoichiometric_matrix: dict[str, dict[str, float]],
    flux_vector: dict[str, float],
) -> dict[str, float]:
    """
    Multiplies a stoichiometric matrix with a flux vector to get the net stoichiometry.
    The stoichiometric matrix is a dict of dicts where the outer key is the reaction id,
    and the inner dict is a mapping of metabolite ids to their stoichiometric coefficients.
    The flux vector is a dict mapping reaction ids to their flux values.
    Returns a dict mapping metabolite ids to their net stoichiometric coefficients.
    """
    net_stoichiometry = defaultdict(float)
    for reaction_id, stoichiometry in stoichiometric_matrix.items():
        flux_value = flux_vector.get(reaction_id, 0.0)
        for metabolite_id, coefficient in stoichiometry.items():
            net_stoichiometry[metabolite_id] += coefficient * flux_value
    return dict(net_stoichiometry)


def unionize_unique_flux_vector(
    flux_vector: dict[str, float],
    unionized_stoichiometric_matrix: dict[str, dict[str, float]],
) -> dict[str, float]:
    """
    For every reaction not in the flux vector, but present in the unionized stoichiometric
    matrix, we add it to the flux vector with a flux value of 0.
    """

    for reaction_id in unionized_stoichiometric_matrix.keys():
        if reaction_id not in flux_vector:
            flux_vector[reaction_id] = 0.0
    return flux_vector


def get_all_samples_with_same_input_output_flux(
    sample_results: list[SampleSpecificResults],
) -> dict[tuple[tuple[str, float], ...], list[int]]:
    flux_to_samples = defaultdict(list)

    for sample_result in sample_results:
        temp_exchange_fluxes = {
            rxn.id: rxn.flux_added  # ty: ignore [unresolved-attribute]
            for rxn in sample_result.reactions
            if rxn.is_temporary_exchange  # ty: ignore [unresolved-attribute]
        }
        flux_tuple = tuple(sorted(temp_exchange_fluxes.items()))

        flux_to_samples[flux_tuple].append(sample_result.sample_id)

    return dict(flux_to_samples)


def save_unionized_results_per_task(
    output_dir: Path | str,
    initial_unionized_results: InitialUnionizedResults,
    unionized_cobra_model: Model,
    task_id: str,
    output_prefix: str = "unionized_results",
    output_extension: str = ".json",
) -> None:
    if not isinstance(output_dir, (Path, str)):
        raise ValueError(f"output_dir must be a Path or str, got {type(output_dir)}")
    elif isinstance(output_dir, str):
        output_dir = Path(output_dir)
    if not output_dir.exists():
        output_dir.mkdir(parents=True, exist_ok=True)

    output_file_name = f"{output_prefix}_Task_{task_id}{output_extension}"
    output_file_path = output_dir / output_file_name
    with open(output_file_path, "w") as f:
        json.dump(initial_unionized_results.__dict__, f, indent=4)

    output_model_file_name = f"{output_prefix}_Task_{task_id}_model.json"
    save_json_model(unionized_cobra_model, output_dir / output_model_file_name)
    print(f"Unionized results for task {task_id} saved to {output_file_path}")


def unionize_results_for_single_task(
    task_id: int,
    output_dir: Path | str,
    results_dir: Path | str,
    base_model: Model,
    output_prefix: str = "unionized_results",
    output_extension: str = ".json",
) -> tuple[Model, InitialUnionizedResults] | tuple[None, None]:
    """
    If a task has multiple unique input output flux vectors,
    we create a unionized stoichiometric matrix for each unique input output flux vector,
    and save the results for each unique input output flux vector as a separate task.
    We however only return the first unionized model and results,
    as they are all equivalent in terms of the input output flux vector,
    and the unionized stoichiometric matrix.
    """
    if isinstance(output_dir, str):
        output_dir = Path(output_dir)
    sample_results = get_all_sample_specific_results(
        results_dir,
        task_id,
        base_model,
    )
    if not sample_results:
        return None, None
    flux_samples = get_all_samples_with_same_input_output_flux(sample_results)
    if len(flux_samples) == 1:
        full_task_id = str(task_id)
    first_model = None
    first_results = None
    for idx, (flux_vector, sample_ids) in enumerate(flux_samples.items(), 1):
        # Save the unionized results for this task
        if len(flux_samples) > 1:
            full_task_id = f"{task_id:03d}_sub_{idx:03d}"

        samples_in_union = sample_ids
        number_of_samples_in_union = len(samples_in_union)
        input_output_flux_vector = list(flux_vector)
        original_unionized_stoichiometric_matrix = (
            create_stoichiometric_matrix_from_reactions(
                [
                    rxn
                    for sample_result in sample_results
                    if sample_result.sample_id in samples_in_union
                    for rxn in sample_result.reactions
                ]
            )
        )
        unique_flux_vector_sets, samples_per_flux_vector_set = get_all_unique_flux_vectors(
            [
                sample_result
                for sample_result in sample_results
                if sample_result.sample_id in samples_in_union
            ]
        )
        unique_flux_vector_sets = {
            idx: unionize_unique_flux_vector(
                flux_vector, original_unionized_stoichiometric_matrix
            )
            for idx, flux_vector in enumerate(unique_flux_vector_sets.values())
        }
        amount_of_unique_flux_vector_sets = len(unique_flux_vector_sets)

        amount_of_samples_per_flux_vector_set = {
            idx: len(sample_ids)
            for idx, sample_ids in enumerate(samples_per_flux_vector_set.values())
        }
        representative_sample_per_flux_vector_set = {
            idx: list(sample_ids)[0]
            for idx, sample_ids in enumerate(samples_per_flux_vector_set.values())
        }

        initial_unionized_results = InitialUnionizedResults(
            task_id=full_task_id,
            samples_in_union=samples_in_union,
            number_of_samples_in_union=number_of_samples_in_union,
            input_output_flux_vector=input_output_flux_vector,
            original_unionized_stoichiometric_matrix=original_unionized_stoichiometric_matrix,
            amount_of_unique_flux_vector_sets=amount_of_unique_flux_vector_sets,
            samples_per_flux_vector_set=samples_per_flux_vector_set,
            amount_of_samples_per_flux_vector_set=amount_of_samples_per_flux_vector_set,
            representative_sample_per_flux_vector_set=representative_sample_per_flux_vector_set,
            original_unique_flux_vector_sets=unique_flux_vector_sets,
        )
        initial_unionized_results._validate_sum_samples_equals_union()
        initial_unionized_results._validate_individual_flux_vectors_yield_same_net_stoichiometry()
        reactions = {
            rxn.id: rxn
            for sample_result in sample_results
            if sample_result.sample_id in samples_in_union
            for rxn in sample_result.reactions
        }
        reactions = set(reactions.values())

        unionized_cobra_model = create_cobra_model(
            reactions=reactions,
            input_output_flux_vector=input_output_flux_vector,
        )
        task_id_from_results = initial_unionized_results.task_id
        task_dir = output_dir / f"Task_{task_id_from_results}"

        save_unionized_results_per_task(
            task_dir,
            initial_unionized_results,
            unionized_cobra_model,
            full_task_id,
            output_prefix,
            output_extension,
        )
        if first_model is None:
            first_model = unionized_cobra_model
            first_results = initial_unionized_results

    if first_model is None or first_results is None:
        raise ValueError(f"No results found for task {task_id} in {results_dir}")

    if len(flux_samples) > 1:
        # todo: make debug logger
        print(
            f"Task {task_id} has {len(flux_samples)} unique input output flux vectors. "
            f"Unionized results saved for each unique flux vector as separate tasks."
        )

    return (first_model, first_results)


def unionize_results_for_all_tasks(
    results_dir: Path | str,
    output_dir: Path | str,
    base_model_path: Path | str,
    task_ids: list[int] | None | int = None,
    prefix: str = "results",
    sample_separator: str = "_Sample",
    task_separator: str = "_Task_",
    output_prefix: str = "unionized_results",
    output_extension: str = ".json",
) -> None:
    base_model = load_json_model(base_model_path)

    for task_id in yield_all_tasks(
        results_dir, task_ids, prefix, sample_separator, task_separator
    ):
        unionize_results_for_single_task(
            task_id,
            output_dir,
            results_dir,
            base_model,
            output_prefix=output_prefix,
            output_extension=output_extension,
        )


if __name__ == "__main__":
    results_dir = Path(
        "/home/p70088775/git/SWAMP/data/SWAMP_results"
        "/new_API_flux_weighted_GTeX_gene_level_Nicolas_2026_04_02/individual_runs/"
    )
    output_dir = Path(
        "/home/p70088775/git/SWAMP/data/SWAMP_results"
        "/new_API_flux_weighted_GTeX_gene_level_Nicolas_2026_04_02/unionized_runs/"
    )
    base_model_path = Path(
        "/home/p70088775/git/SWAMP/data/SWAMP_results"
        "/new_API_flux_weighted_GTeX_gene_level_Nicolas_2026_04_02/irreversible_cobra_model.json"
    )

    task_id = 30
    unionize_results_for_all_tasks(results_dir, output_dir, base_model_path, task_ids=task_id)
    # todo:add ability to use task_result file which contains all tasks and their results
    # and to use that to only unionize subsets of tasks

    # todo: recompute reaction sets by flux vector
