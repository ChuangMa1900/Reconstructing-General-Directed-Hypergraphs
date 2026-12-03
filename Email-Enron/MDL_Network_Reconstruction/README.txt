> **AI-generated documentation:** This README was generated with the assistance of artificial intelligence based on the current MATLAB implementation and public function interfaces. If the source code or function interfaces are modified, this document should be reviewed and updated accordingly.

# MDL Network Reconstruction

## Overview

`MDL_Network_Reconstruction` is a MATLAB package for reconstructing directed networks and directed higher-order networks from low-resolution interaction observations.

The package contains:

- one minimum-description-length-based reconstruction method;
- two frequency-based Top-\(K\) comparison methods;
- one description-length evaluation function;
- two network reconstruction accuracy evaluation functions.

The package exposes six public functions. All remaining implementation functions are stored in the `private` directory and should not be called directly from outside the package.

## Directory Structure

```text
MDL_Network_Reconstruction/
│
├── README.md
│
├── MDL_Reconstruct_Network.m
├── Reconstruct_Network_topk_by_order.m
├── Reconstruct_Network_topk_global.m
│
├── calculate_network_description_length.m
├── calculate_network_reconstruction_metrics.m
├── calculate_network_f1_by_order.m
│
└── private/
    ├── Gener_Data_From_Directed_Interaction.m
    ├── frequent_to_directed_candidate.m
    ├── frequent_itemsets_mining.m
    ├── candidate_mdl_selection_OrderBlockStable.m
    ├── candidate_mdl_forward_BlockStable_InitCT.m
    ├── candidate_cover_mdl.m
    ├── candidate_cover_add_one.m
    ├── candidate_cover_delete_one.m
    ├── candidate_mdl_from_cover.m
    ├── solve_min_nonnegative_integer.m
    ├── make_blocks_by_N.m
    ├── directed_incidence_to_order_groups.m
    └── other internal helper functions
```

## Public Functions

The six externally callable functions are:

```matlab
MDL_Reconstruct_Network
Reconstruct_Network_topk_by_order
Reconstruct_Network_topk_global
calculate_network_description_length
calculate_network_reconstruction_metrics
calculate_network_f1_by_order
```

Functions stored in `private` are implementation details and are accessible only to functions located in the package root directory.

## Data Representation

### Low-Resolution Interaction Sequence

The observed interaction sequence is represented by a cell array:

```matlab
S = {S{1},S{2},...,S{T}};
```

At time step `t`, `S{t}` contains signed node identifiers:

- a positive identifier denotes a source node;
- a negative identifier denotes a target node;
- repeated identifiers denote repeated participation in the corresponding role.

For example:

```matlab
S{t} = [1,1,3,-2,-4];
```

This observation indicates that:

- nodes `1` and `3` appear as source nodes;
- nodes `2` and `4` appear as target nodes;
- node `1` appears twice as a source node.

The interaction sequence is internally converted into two sparse count matrices:

```matlab
C_source    % N × T source-node count matrix
C_target    % N × T target-node count matrix
```

These matrices are concatenated as:

```matlab
DIM = [C_source;C_target];
```

Thus, `DIM` is a `2N × T` directed interaction count matrix:

- the first `N` rows correspond to source-node counts;
- the last `N` rows correspond to target-node counts.

Before frequent-itemset mining, the count matrix is converted into a binary transaction matrix using:

```matlab
spones(DIM)
```

Therefore, frequent-itemset mining considers whether a node appears in a transaction, rather than how many times it appears.

### Directed Incidence Matrix

A true or reconstructed directed network is represented by an incidence matrix:

```matlab
CT
```

where `CT` is an `N × M` matrix and each column represents one directed edge or directed hyperedge.

The entries have the following meanings:

```text
 1 : source node
-1 : target node
 0 : node not participating in the edge
```

For example:

```matlab
e = [1;1;-1;0];
```

represents a directed third-order interaction containing:

- nodes `1` and `2` as source nodes;
- node `3` as a target node;
- node `4` as a nonparticipating node.

The order of an edge is the number of its nonzero entries:

```matlab
order = sum(abs(e));
```

Each valid directed edge or directed hyperedge should contain at least one source node and at least one target node.

## Installation and Path Setup

Only the package root directory should be added to the MATLAB search path.

If the current MATLAB folder contains the package folder, use:

```matlab
addpath(fullfile(pwd,'MDL_Network_Reconstruction'));
```

For the following project structure:

```text
Project/
├── main.m
└── MDL_Network_Reconstruction/
```

a more robust setup inside `main.m` is:

```matlab
mainFolder = fileparts(mfilename('fullpath'));

modulePath = fullfile( ...
    mainFolder, ...
    'MDL_Network_Reconstruction');

if ~isfolder(modulePath)
    error('The MDL_Network_Reconstruction folder was not found.');
end

addpath(modulePath);
```

Do not separately add the `private` directory:

```matlab
% Do not use
addpath(fullfile( ...
    modulePath, ...
    'private'));
```

It is also preferable not to use:

```matlab
% Not recommended
addpath(genpath(modulePath));
```

The functions inside `private` are automatically available to the six public functions.

To verify the package installation, run:

```matlab
which MDL_Reconstruct_Network
which Reconstruct_Network_topk_by_order
which Reconstruct_Network_topk_global
which calculate_network_description_length
which calculate_network_reconstruction_metrics
which calculate_network_f1_by_order
```

Each command should return a file located directly under:

```text
MDL_Network_Reconstruction/
```

## Reconstruction Methods

### 1. MDL-Based Reconstruction

```matlab
[CT,L,CT_Order,E_Order] = MDL_Reconstruct_Network( ...
    S,N,maxOrder,minsup,blockFactor,k_max);
```

This function reconstructs a directed network or directed higher-order network using the minimum description length principle.

The procedure first mines frequent directed candidates and then performs MDL-based candidate selection. The selection procedure considers the description length of both the reconstructed structure and the observed interaction data.

#### Inputs

```text
S
```

Low-resolution directed interaction sequence.

```text
N
```

Number of nodes.

```text
maxOrder
```

Maximum interaction order considered during candidate generation.

```text
minsup
```

Minimum support threshold used in frequent-itemset mining.

When:

```matlab
0 < minsup && minsup < 1
```

`minsup` is interpreted as a support proportion.

When:

```matlab
minsup >= 1
```

`minsup` is interpreted as a minimum support count.

```text
blockFactor
```

Factor used to determine the data-block length in the block-stability criterion.

```text
k_max
```

Maximum number of leading candidates examined during each forward-selection iteration.

#### Outputs

```text
CT
```

Final reconstructed directed incidence matrix.

```text
L
```

Total description length of the reconstructed structure and the observed data.

```text
CT_Order
```

Cell array containing the reconstructed incidence matrices grouped by interaction order.

The convention is:

```matlab
CT_Order{1}    % second-order edges
CT_Order{2}    % third-order edges
CT_Order{k-1}  % k-th-order edges
```

```text
E_Order
```

Cell array containing the reconstructed directed edges or directed hyperedges in edge-list form, grouped by interaction order.

#### Example

```matlab
[CT_MDL,L_MDL,CT_Order_MDL,E_Order_MDL] = ...
    MDL_Reconstruct_Network( ...
        S,N,maxOrder,minsup,blockFactor,k_max);
```

---

### 2. Order-Wise Frequency Top-\(K\)

```matlab
[CT,CT_Order,E_Order] = ...
    Reconstruct_Network_topk_by_order( ...
        S,N,maxOrder,minsup,M);
```

This comparison method performs frequency-based Top-\(K\) selection independently within each interaction order.

The vector `M` specifies the true number of edges at each order:

```matlab
M = [M2,M3,...,MmaxOrder];
```

The correspondence is:

```matlab
M(1)    % true number of second-order edges
M(2)    % true number of third-order edges
M(k-1)  % true number of k-th-order edges
```

The required relationship is:

```matlab
numel(M) == maxOrder-1
```

For each order, the candidates are ranked by their support counts. The method selects all candidates whose support is not lower than the support of the candidate at the specified cutoff.

If multiple candidates have the same support at the cutoff position, all tied candidates are retained. Therefore, the final number of selected candidates at an order may be larger than the corresponding value in `M`.

#### Example

```matlab
M = [50,20];

[CT_ByOrder,CT_Order_ByOrder,E_Order_ByOrder] = ...
    Reconstruct_Network_topk_by_order( ...
        S,N,maxOrder,minsup,M);
```

In this example:

- `50` candidates are targeted among second-order candidates;
- `20` candidates are targeted among third-order candidates;
- cutoff ties are retained.

---

### 3. Global Frequency Top-\(K\)

```matlab
[CT,CT_Order,E_Order] = ...
    Reconstruct_Network_topk_global( ...
        S,N,maxOrder,minsup,M);
```

This comparison method pools candidates from all interaction orders and performs a single global frequency-based Top-\(K\) selection.

The global target number is:

```matlab
K = sum(M);
```

All candidates are compared according to their support counts, regardless of interaction order.

If multiple candidates are tied at the global cutoff support, all tied candidates are retained. Therefore, the number of reconstructed candidates may exceed `sum(M)`.

Unlike the order-wise method, this method does not require the reconstructed number of edges at each individual order to match the corresponding element of `M`.

#### Example

```matlab
M = [50,20];

[CT_Global,CT_Order_Global,E_Order_Global] = ...
    Reconstruct_Network_topk_global( ...
        S,N,maxOrder,minsup,M);
```

The method uses:

```matlab
K = 70;
```

as the global target number.

## Evaluation Functions

### 4. Description-Length Evaluation

```matlab
L = calculate_network_description_length(CT,S,N);
```

This function computes the total description length of a given reconstruction under the same coding scheme used by the MDL reconstruction method.

The description length contains:

1. the description length of the reconstructed directed structure;
2. the description length required to encode the observed interaction data using that structure.

A smaller value indicates a more compact encoding under the adopted MDL model.

Description-length values are directly comparable only when the following are identical:

- observation sequence `S`;
- node number `N`;
- coding scheme;
- candidate representation.

#### Example

```matlab
L_MDL_Check = ...
    calculate_network_description_length( ...
        CT_MDL,S,N);

L_ByOrder = ...
    calculate_network_description_length( ...
        CT_ByOrder,S,N);

L_Global = ...
    calculate_network_description_length( ...
        CT_Global,S,N);
```

The value returned by the MDL method can be independently verified using:

```matlab
assert(abs(L_MDL-L_MDL_Check) < 1e-10, ...
    'The MDL values are inconsistent.');
```

---

### 5. Overall Reconstruction Metrics

```matlab
[ERR,F1] = ...
    calculate_network_reconstruction_metrics( ...
        edges_matrix,CT);
```

This function compares a true directed network with a reconstructed directed network.

#### Inputs

```text
edges_matrix
```

An `N × M_true` true directed incidence matrix.

```text
CT
```

An `N × M_pred` reconstructed directed incidence matrix.

#### Exact Matching Rule

A reconstructed edge is considered correct only when its complete signed incidence column is identical to a true edge.

Therefore:

- the participating nodes must be identical;
- source and target roles must be identical;
- the interaction order must be identical.

An edge with one incorrect node or one reversed role is not treated as a partial match.

Duplicate columns are removed from both matrices before evaluation.

#### Definitions

Let:

```text
TP : number of correctly reconstructed edges
FP : number of reconstructed edges not present in the true network
FN : number of true edges not present in the reconstructed network
```

The number of true and predicted edges is:

```text
num_true = TP + FN
num_pred = TP + FP
```

The metrics are:

```text
ERR = (FP + FN) / num_true
F1  = 2TP / (num_true + num_pred)
```

Equivalently:

```text
F1 = 2TP / (2TP + FP + FN)
```

Because `ERR` is normalized by the number of true edges rather than by the union size, it may be greater than `1` when the number of false-positive edges is large.

#### Empty-Set Conventions

If both networks are empty:

```text
ERR = 0
F1  = 1
```

If exactly one network is empty:

```text
ERR = 1
F1  = 0
```

#### Example

```matlab
[ERR_MDL,F1_MDL] = ...
    calculate_network_reconstruction_metrics( ...
        edges_matrix,CT_MDL);

[ERR_ByOrder,F1_ByOrder] = ...
    calculate_network_reconstruction_metrics( ...
        edges_matrix,CT_ByOrder);

[ERR_Global,F1_Global] = ...
    calculate_network_reconstruction_metrics( ...
        edges_matrix,CT_Global);
```

---

### 6. Order-Wise Reconstruction Metrics

```matlab
[ERR_Order,F1_Order] = ...
    calculate_network_f1_by_order( ...
        edges_matrix,CT);
```

This function groups the true and reconstructed directed edges by interaction order and independently computes `ERR` and `F1` for each order.

The output convention is:

```matlab
ERR_Order(1)  % ERR for second-order edges
ERR_Order(2)  % ERR for third-order edges
ERR_Order(k-1)% ERR for k-th-order edges

F1_Order(1)   % F1 for second-order edges
F1_Order(2)   % F1 for third-order edges
F1_Order(k-1) % F1 for k-th-order edges
```

The length of the output vectors is determined by the highest interaction-order group appearing in either the true or reconstructed network.

For a particular order:

- if the true and reconstructed edge sets are both empty, `ERR=0` and `F1=1`;
- if exactly one of the two sets is empty, `ERR=1` and `F1=0`;
- otherwise, the overall metric function is applied to that order.

#### Example

```matlab
[ERR_Order_MDL,F1_Order_MDL] = ...
    calculate_network_f1_by_order( ...
        edges_matrix,CT_MDL);

[ERR_Order_ByOrder,F1_Order_ByOrder] = ...
    calculate_network_f1_by_order( ...
        edges_matrix,CT_ByOrder);

[ERR_Order_Global,F1_Order_Global] = ...
    calculate_network_f1_by_order( ...
        edges_matrix,CT_Global);
```

## Complete Example

```matlab
%% Load the package

modulePath = fullfile( ...
    pwd, ...
    'MDL_Network_Reconstruction');

if ~isfolder(modulePath)
    error('The MDL_Network_Reconstruction folder was not found.');
end

addpath(modulePath);

%% Parameters

N = 100;
maxOrder = 3;
minsup = 0.01;

blockFactor = 1;
k_max = 500;

% True numbers of second- and third-order edges
M = [50,20];

%% MDL-based reconstruction

[CT_MDL,L_MDL,CT_Order_MDL,E_Order_MDL] = ...
    MDL_Reconstruct_Network( ...
        S,N,maxOrder,minsup,blockFactor,k_max);

%% Order-wise Top-K reconstruction

[CT_ByOrder,CT_Order_ByOrder,E_Order_ByOrder] = ...
    Reconstruct_Network_topk_by_order( ...
        S,N,maxOrder,minsup,M);

%% Global Top-K reconstruction

[CT_Global,CT_Order_Global,E_Order_Global] = ...
    Reconstruct_Network_topk_global( ...
        S,N,maxOrder,minsup,M);

%% Description-length evaluation

L_MDL_Check = ...
    calculate_network_description_length( ...
        CT_MDL,S,N);

L_ByOrder = ...
    calculate_network_description_length( ...
        CT_ByOrder,S,N);

L_Global = ...
    calculate_network_description_length( ...
        CT_Global,S,N);

L_all = [ ...
    L_MDL, ...
    L_ByOrder, ...
    L_Global];

%% Overall reconstruction metrics

[ERR_MDL,F1_MDL] = ...
    calculate_network_reconstruction_metrics( ...
        edges_matrix,CT_MDL);

[ERR_ByOrder,F1_ByOrder] = ...
    calculate_network_reconstruction_metrics( ...
        edges_matrix,CT_ByOrder);

[ERR_Global,F1_Global] = ...
    calculate_network_reconstruction_metrics( ...
        edges_matrix,CT_Global);

ERR_all = [ ...
    ERR_MDL, ...
    ERR_ByOrder, ...
    ERR_Global];

F1_all = [ ...
    F1_MDL, ...
    F1_ByOrder, ...
    F1_Global];

%% Order-wise reconstruction metrics

[ERR_Order_MDL,F1_Order_MDL] = ...
    calculate_network_f1_by_order( ...
        edges_matrix,CT_MDL);

[ERR_Order_ByOrder,F1_Order_ByOrder] = ...
    calculate_network_f1_by_order( ...
        edges_matrix,CT_ByOrder);

[ERR_Order_Global,F1_Order_Global] = ...
    calculate_network_f1_by_order( ...
        edges_matrix,CT_Global);

%% Display results

disp('Description lengths:');
disp(L_all);

disp('Overall ERR values:');
disp(ERR_all);

disp('Overall F1 values:');
disp(F1_all);
```

## Candidate Generation

The three reconstruction methods operate on candidates generated by frequent-itemset mining.

A candidate is retained only when:

- it contains at least one source node;
- it contains at least one target node;
- the same node does not simultaneously appear as both source and target;
- its support satisfies the specified minimum-support threshold.

Consequently, a true edge whose support is lower than `minsup` will not enter the candidate set and cannot be recovered by any of the reconstruction methods.

The two Top-\(K\) methods select candidates only from this filtered candidate set.

## Tie Handling in the Top-\(K\) Methods

Both frequency-based comparison methods retain all candidates tied at the cutoff support.

For example, suppose the sorted supports are:

```matlab
supportSorted = [20,18,15,15,15,12];
K = 3;
```

The cutoff support is:

```matlab
supportThreshold = 15;
```

Therefore, five candidates are retained rather than three.

This behavior is intentional and ensures that candidates with identical support values are treated consistently.

## Requirements

The package requires:

- MATLAB;
- MATLAB Optimization Toolbox.

The Optimization Toolbox is required because the MDL encoding procedure solves nonnegative integer optimization problems.

Sparse matrices are used throughout the implementation to reduce memory consumption.

## Notes

- Node identifiers in `S` must be valid integers between `1` and `N` in absolute value.
- Positive identifiers represent source nodes.
- Negative identifiers represent target nodes.
- The values in `M` must be nonnegative integers.
- `numel(M)` must equal `maxOrder-1` for the order-wise Top-\(K\) method.
- Duplicate edges are removed before calculating reconstruction metrics.
- Edge matching is exact and role-sensitive.
- The reported `ERR` may exceed `1`.
- Description lengths should be compared only under the same observations and coding scheme.
- Empty true and predicted edge sets are treated as a perfect match.
- The package root directory should be added to the MATLAB path, but the `private` directory should not be added separately.

## Troubleshooting

### A Public Function Cannot Be Found

Run:

```matlab
which -all MDL_Reconstruct_Network
```

and verify that MATLAB is using the version located in:

```text
MDL_Network_Reconstruction/
```

If multiple versions are found, remove obsolete directories from the MATLAB path and run:

```matlab
clear functions
rehash
```

### A Private Function Cannot Be Found

A private function such as:

```matlab
directed_incidence_to_order_groups
```

must be called from one of the public functions located directly in the package root directory.

Do not call it directly from an external script, and do not add the `private` directory separately to the MATLAB path.

Verify that the structure is:

```text
MDL_Network_Reconstruction/
├── calculate_network_f1_by_order.m
└── private/
    └── directed_incidence_to_order_groups.m
```

### MATLAB Uses an Old Function Version

Check all visible versions:

```matlab
which -all Reconstruct_Network_topk_by_order
which -all Reconstruct_Network_topk_global
which -all calculate_network_f1_by_order
```

Remove duplicate or outdated copies from the MATLAB path.

## Public API Summary

| Function | Purpose |
|---|---|
| `MDL_Reconstruct_Network` | MDL-based directed network reconstruction |
| `Reconstruct_Network_topk_by_order` | Order-wise frequency Top-\(K\) reconstruction |
| `Reconstruct_Network_topk_global` | Global frequency Top-\(K\) reconstruction |
| `calculate_network_description_length` | Description-length evaluation |
| `calculate_network_reconstruction_metrics` | Overall ERR and F1 evaluation |
| `calculate_network_f1_by_order` | Order-wise ERR and F1 evaluation |