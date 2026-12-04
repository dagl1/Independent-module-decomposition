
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
