    """
    The goal of the algorithm is to find among all the different models that comprise the
    union model, independent stoichiometrically identical choices.
    For instance if going from x (set of metabolites) to y (set of metabolites)
    can be done through two different reactions, then these two reactions (or reaction sets)
    as the reactions could be lumped into a single reaction) are stoichiometrically identical

    The goal is to decompose a large set of reaction sets into a combinatorial set of independent choices
    such that we can say what a choice goes from (which emtabolites to which) and each option
    contains 1 or more reactions. Describing a set of samples instead of 12 unique reaction sets
    could be desribed as: 2 x 3 x 2.

    It can be the case that one or more options inside a choice are further subdividable
    for instance we would have: route 1, or route 2, where route 2 has two options:
    2a, or 2b and at this elevel 2a and 2b are stoichiometrically identical. No sample would
    thus take both 2a or 2b, and if a sample takes route 2, it would take either 2a or 2b.
    but never route 1 and route 2 at the same time.

    Finding these independent choices is the goal of this algorithm.
    At the highest level, each different reaction set (from input to output metabolites)
    is a choice as they are stoichiometrically identical. We then attempt to find the next
    largest set of reactions spanning some metabolites, as the full input to output
    is also describes as choice_n + choice_n+1.

    From the algorithmic perspective it might be beneficial to attempt to describe a route not
    as a set of reactions ,but by what inputs/output metabolites they connect. Note the
    following example does not have more than 1 input/output metabolite per reaciton but
    should suffice in denoting how it would work.
    A -> r_1 -> B -> r_2 -> C -> r_3 -> D -> r_4 -> F

    B->r_5 -> E -> r_6 -> D

    E -> r_7 -> D

    F -> r_8 -> G

    G-> r_11 -> H -> r_12 -> I -> r_13  -> J -> r_14 -> N

    G -> r_21 -> O -> r_22 -> P -> r_23 -> N

    G-> r_15 -> K -> r_17 -> L -> r_18 -> M -> r_19 ->N

    G-> r_16 -> K

    H -> r_24 -> L

    M -> r_20 -> N

    I -> r_25 M

A --r_1--> B --r_2--> C --r_3--> D --r_4--> F
|         r_7------->D
|         |          ^
+--r_5--> E --r_6----+

                       F --r_8--> G

                            G --r_11--> H --r_12--> I --r_13--> J --r_14----------------+
                            |           |             |                                 |
                            |           |             +--r_25-->  M ------+ r_20---------
                            |           |                         ^       |             |
                            |           +--r_24--> L --r_18-------+       |             |
                            |                      ^                      + r_19--------+
                            +--r_15--> K --r_17----+                                    |
                            |          ^                                                |
                            |          |                                                |
                            +--r_16----+                                                |
                            |                                                           |
                            +--r_21--> O --r_22--> P --r_23----------------------------> N

This network has 3 constant reactions, r_1, r_4, r_8,
and two indpeendent choices, from A->F and from G->N.
from A to F has two choices, either r_2->r_3 or E to D,
which itself has two choices, either r_5->r_6 or r_7.

so we have C1 = {r_2->r_3, C1.1 = {r_5->r_6, r_5->r_7}}.
The second choice is from G to N, which has two choices, either
using metabolites O and P ( r_21->r_22->r_23)
or the rest of the solutions which are all stoichiometrically identical:
Ignoring OP path we have G->N with M or without M
The without M is G H I J N, the M choice further contains two choices (G->M) + M -> N
M-> N can be done through r_19 and r_20
while G->M is further divided with I or without I, with I only is G->H->I->M,
while without I is G-> H -> L -> M or G->K->L->M
where g->K can be done through r_15 or r_16,

"""

# ---------------------------------------------------------------------------

# Algorithm: Stoichiometrically Independent Choice Decomposition

# ---------------------------------------------------------------------------

#

# GOAL

# ----

# Given a union COBRA model built from N samples (each sample being one

# feasible reaction route sharing boundary conditions), decompose the

# variable reactions into a minimal hierarchy of INDEPENDENT CHOICES such that

#

# total unique reaction sets  ≡  |C1| × |C2| × ... × |Ck|

#

# where each Ci is one independent binary (or k-ary) decision point and

# |Ci| is the number of alternatives at that decision

#

# DEFINITION: Stoichiometrically identical alternatives

# ------------------------------------------------------

# Two routes R_a and R_b from metabolite set X to metabolite set Y are

# "stoichiometrically identical alternatives" when

# • Both produce the same net stoichiometric transformation X → Y

# • No sample ever uses reactions from BOTH R_a and R_b for that

# particular sub-function (they are mutually exclusive per sample)

# • Together they cover all samples that require the X → Y transformation

#

# DEFINITION: Constant reactions

# --------------------------------

# A reaction r is GLOBALLY CONSTANT if it appears in every sample

# A reaction r is LOCALLY CONSTANT within a branch B if it appears in

# every sample that enters branch B (but not necessarily all samples globally)

#

# ---------------------------------------------------------------------------

# WORKED EXAMPLE  (adjacency list — each arrow is one reaction)

# ---------------------------------------------------------------------------

#

# A --r_1--> B --r_2--> C --r_3--> D --r_4--> F

# B --r_5--> E --r_6--> D

# E --r_7--> D

#

# F --r_8--> G

#

# G --r_11--> H --r_12--> I --r_13--> J --r_14--> N

# G --r_15--> K --r_17--> L --r_18--> M --r_19--> N

# G --r_16--> K                       M --r_20--> N

# H --r_24--> L

# I --r_25--> M

# G --r_21--> O --r_22--> P --r_23--> N

#

# ASCII: A → F sub-network

# ─────────────────────────

#

# A ──r_1──► B ──r_2──► C ──r_3──► D ──r_4──► F

# └───r_5──► E ──r_6──►┤

# └──r_7──►┘

#

# ASCII: G → N sub-network

# ─────────────────────────

#

# ┌────r_11────► H ──r_12──► I ──r_13──► J ──r_14──┐

# │              │           │                      │

# │              r_24        r_25                   │

# │              │           │                      ▼

# G ──────┤        ┌──► K──r_17──►  L ──r_18──► M ──r_19─► N

# │        │                             │          ▲

# ├──r_15──┤                             └──r_20────┘

# └──r_16──┘

# │

# └────r_21────► O ──r_22──► P ──r_23────────────► N

#

# GLOBAL CONSTANTS (present in every sample): r_1, r_4, r_8

#

# ---------------------------------------------------------------------------

# HIERARCHICAL CHOICE DECOMPOSITION

# ---------------------------------------------------------------------------

#

# Full path = r_1 + [C1] + r_4 + r_8 + [C2]

#

# C1: B → D  ─────────────────────────────────────────────────────────────────

# Option A:  {r_2, r_3}              B──r_2──►C──r_3──►D

# Option B:  {r_5} + C1.1            B──r_5──►E──?──►D

# │

# │   NOTE: r_5 is LOCALLY CONSTANT within option B

# │   The actual choice is only between r_6 and r_7

# │

# └── C1.1: E → D

# Option B1: {r_6}

# Option B2: {r_7}

#

# C2: G → N  ─────────────────────────────────────────────────────────────────

# Option A:  {r_21, r_22, r_23}      G→O→P→N  (O-P path)

# Option B:  C2.1                    all other G→N paths

# │

# └── C2.1: terminal step into N

# Option B1 (via J): {r_11, r_12, r_13, r_14}

# │                  G──r_11──►H──r_12──►I──r_13──►J──r_14──►N

# │                  locally constant within B1: r_11, r_12

# │

# Option B2 (via M): C2.2 (M→N) + C2.3 (G→M)

# │

# ├── C2.2: M → N

# │     Option B2a: {r_19}

# │     Option B2b: {r_20}

# │

# └── C2.3: G → M

# Option B2_i   (via H→I): {r_11, r_12, r_25}

# Option B2_ii  (via H→L): {r_11, r_24, r_18}

# │             locally constant for i & ii: r_11

# Option B2_iii (via K→L): C2.4 + {r_17, r_18}

# │             locally constant within iii: r_17, r_18

# │

# └── C2.4: G → K

# Option B2_iii_a: {r_15}

# Option B2_iii_b: {r_16}

#

# All non-O-P paths from G to N (full enumeration)

# P1: {r_11, r_12, r_13, r_14}                G──►H──►I──►J──►N

# P2: {r_11, r_12, r_25} + {r_19|r_20}        G──►H──►I──►M──►N

# P3: {r_11, r_24, r_18} + {r_19|r_20}        G──►H──►L──►M──►N

# P4: {r_15|r_16, r_17, r_18} + {r_19|r_20}   G──►K──►L──►M──►N

#

# ---------------------------------------------------------------------------

# CORRECTIONS TO PREVIOUS DESCRIPTION

# ---------------------------------------------------------------------------

# OLD (wrong):  "C1 = {r_2->r_3, C1.1 = {r_5->r_6, r_5->r_7}}"

# Problem: implies r_5 appears twice as part of different options, making it

# look like a choice. In fact r_5 is locally constant (always required once

# option B is chosen). Only r_6 vs r_7 is the real sub-choice

# CORRECT:      C1 option A = {r_2, r_3};  C1 option B = {r_5} + C1.1

# C1.1 = {r_6} | {r_7}

#

# OLD (incomplete):  "without I is G→H→L→M or G→K→L→M"

# Problem: treats two distinct paths (H→L vs K→L) as a flat list without

# noting the sub-choice between them (C2.3 options B2_ii vs B2_iii above)

# Also, "with I or without I" framing only applies within C2.3 (G→M paths)

# the J-path in C2.1 also passes through I, which could confuse the label

#

# ---------------------------------------------------------------------------

# ALGORITHMIC APPROACH — TWO OPTIONS

# ---------------------------------------------------------------------------

#

# APPROACH A — Graph topology first

# Parse the stoichiometric graph; locate branch/merge nodes; recursively

# decompose each sub-graph into a choice tree

# Pros:  interpretable, works without sample data

# Cons:  complex for non-series-parallel graphs; cannot distinguish which

# branches are actually used in the data

#

# APPROACH B — Sample co-occurrence (RECOMMENDED)

# Drive the decomposition entirely from observed sample reaction sets

#

# 1. For every pair of variable reactions, compute

# cooccur[r_i, r_j] = number of samples containing both

# 2. Reactions with cooccur == 0 are MUTUALLY EXCLUSIVE (alternative routes)

# 3. Build an "exclusion graph": nodes = variable reactions

# edges = mutual exclusion

# 4. Find CLIQUES in the exclusion graph; each clique is one Choice

# (all reactions in the clique are pairwise alternatives)

# 5. Within each choice option, reactions that ALWAYS co-occur can be merged

# into a single "route atom" (locally constant group)

# 6. Recurse on each route atom's remaining variable reactions

#

# Why preferred

# - Works for any graph topology, not just series-parallel

# - Validated directly by data; no topology parsing required

# - Locally constant reactions emerge naturally from step 5

#

# Sketch

#

# def decompose_choices(variable_reactions, sample_sets)

# cooccur = build_cooccurrence(variable_reactions, sample_sets)

# exclusive_pairs = {(a,b) for (a,b), n in cooccur.items() if n == 0}

# route_atoms = merge_always_cooccurring(variable_reactions, cooccur)

# choices = find_choice_groups(route_atoms, exclusive_pairs)

# return {

# choice_id: {

# option_id: decompose_choices(option_reactions, sub_samples)

# for option_id, option_reactions in choice.items()

# }

# for choice_id, choice in choices.items()

# }

#

# ---------------------------------------------------------------------------
