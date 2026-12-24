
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

```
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

A --r_1--> B --r_2--> C --r_3--> D --r_4--> F --r_8--> G
|         r_7------->D
|         |          ^
+--r_5--> E --r_6----^

                   
        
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

```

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
where g->K can be done through r_15 or r_16.
\

Edit:

I was reading up on Independent Component Analysis and while this itself is not entirely relevant here, I was asking some LLM to explain something to me, which subsequently lead me to let it also describe the goal (and potentially a procedure, but let's see whether that is actually true) of identifying these independent module. I will post that here too as it might lead to something to investigate (it utilises binary matrix factorization which I initially tried and then moved away from, as it didn't work well with nested- and multiple-options per module, but this description seems to indicate that there could be things to further investigate there - or not, LLMs are always saying stuff); 

### Input & Goal

* **Input:** A matrix $\mathbf{E}$ of shape ($N_{\text{solutions}} \times N_{\text{reactions}}$) where every row is a steady-state flux vector converting the same net inputs to net outputs, and all entries are non-negative ($E_{j,i} \ge 0$; if you have reversible reactions, split them into forward $\ge 0$ and reverse $\ge 0$ columns first).
* **Goal:** Decompose every flux vector $\mathbf{e}_{j}$ into an obligate core plus one chosen partial-flux option from each independent module $m = 1, \dots, M$:

$$\mathbf{e}_{j} = \mathbf{w}_{\text{core}} + \sum_{m=1}^{M} \mathbf{w}_{m,\,k_{m}(j)}, \qquad k_{m}(j) \in \{1, \dots, K_{m}\}$$

---

### Step 1: Extract the Invariant Core ($\mathbf{w}_{\text{core}}$)

1. Compute the minimum flux across all rows for every reaction column $i$:

$$w_{\text{core},i} = \min_{j} E_{j,i}$$

2. Subtract this core from every row to isolate the variable choice flux matrix $\tilde{\mathbf{E}} \ge \mathbf{0}$:

$$\tilde{E}_{j,i} = E_{j,i} - w_{\text{core},i}$$

3. Drop any columns where $\tilde{E}_{:, i} = 0$ across all rows (these reactions never vary across options).

---

### Step 2: Separate Shared "Hub" Reactions (Co-Substrates $A, B$) from Module-Specific Reactions

Shared co-substrates or currency metabolites ($A, B$, ATP, etc.) participate in multiple independent modules, which would artificially link otherwise decoupled modules together if left in the dependency graph.

1. For each remaining variable reaction column $i$, test whether it can be predicted with near-zero error as a linear combination of the other variable columns (e.g., using Ridge/Lasso or checking if removing column $i$ leaves the matrix rank unchanged).
2. Flag columns that are exact linear sums of other reactions (and have high connectivity across many reactions) as shared hub reactions $\mathcal{H}$ (e.g., $A$ and $B$). Set them aside temporarily—you will assign their partial shares back to each module in Step 5.
3. Let $\mathcal{R}_{\text{local}}$ be all remaining module-specific reactions.

---

### Step 3: Cluster $\mathcal{R}_{\text{local}}$ into Independent Modules ($M_1, \dots, M_M$)

1. Compute the pairwise Mutual Information (MI) (or normalized contingency dependence) between every pair of reaction columns $(r_1, r_2) \in \mathcal{R}_{\text{local}}$ across all rows $j$.
   * **Note:** Round flux values to a small tolerance (e.g., $10^{-6}$) before computing MI so floating-point noise doesn't create false unique states.
2. Build an undirected graph where nodes are reactions in $\mathcal{R}_{\text{local}}$, and draw an edge between $r_{1}$ and $r_{2}$ if $\text{MI}(r_1, r_2) > \epsilon$ (e.g., $\epsilon = 10^{-4}$).
3. Find the connected components of this graph. Each connected component is one top-level independent module $M_{m}$ (a set of coupled reactions).

---

### Step 4: Enumerate the $K_{m}$ Options Inside Each Module

For each module $M_{m}$:

1. Slice $\tilde{\mathbf{E}}$ to only the columns belonging to $M_{m}$: $\tilde{\mathbf{E}}_{:,M_{m}}$.
2. Extract the unique rows (up to tolerance $10^{-6}$).
   * The number of unique rows gives you $K_{m}$ (e.g., 2, 5, or 20 options).
   * Assign each row $j$ in your full dataset a categorical option label $k_m(j) \in \{1, \dots, K_m\}$.
3. Check whether a module is primitive or composite:
   * Compute the affine rank $d_{m}$ of the $K_{m}$ unique rows (number of non-zero singular values after centering).
   * If $d_m = K_m - 1$, the $K_{m}$ options are a single indivisible $K_{m}$-way choice.
   * If $d_m < K_m - 1$, those $K_{m}$ options are a constrained combination of smaller sub-modules.

---

### Step 5: Recover Each Option's Exact Partial Fluxes (Including Shared Co-Substrates $A, B$)

Now reconstruct the full partial-flux vector $\mathbf{w}_{m,k}$ across all reactions (including the hub reactions $\mathcal{H}$ set aside in Step 2) for every option $k \in \{1, \dots, K_m\}$ of module $m$:

1. **For reactions inside $M_{m}$:** Read the values directly from the $k$-th unique row of $\tilde{\mathbf{E}}_{:,M_{m}}$ (and $0$ for reactions belonging to other local modules $M_{m' \ne m}$).
2. **For shared hub reactions $h \in \mathcal{H}$ (like co-substrates $A$ and $B$):**
   * Look at all rows $j$ in $\tilde{\mathbf{E}}$ that selected option $k$ in module $m$ (i.e., $k_m(j) = k$).
   * Take the minimum flux of hub reaction $h$ across that subset of rows:

$$w_{m,k,h} = \min_{\{j\,:\,k_{m}(j)=k\}} \tilde{E}_{j,h}$$

   * *(Why this works: Across all solutions choosing option $k$ in module $m$, the other independent modules vary across all their options—taking the minimum strips away every other module's contribution and leaves only option $k$'s baseline share of $h$.)*
3. **Verify exact reconstruction:**
   * Check that for every row $j$:

$$\mathbf{E}_{j} \approx \mathbf{w}_{\text{core}} + \sum_{m=1}^{M} \mathbf{w}_{m,\,k_{m}(j)}$$

   * If any residual remains on a hub reaction $h$ (which happens if some module combinations are forbidden by a global budget constraint), solve a small non-negative linear least-squares regression (`scipy.optimize.nnls`) predicting $\tilde{E}_{:,h}$ from the one-hot indicator matrix of module options $\mathbf{Z}$ to get the exact partial shares.
