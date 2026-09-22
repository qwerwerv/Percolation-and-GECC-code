MATLAB CODE FOR NETWORK PERCOLATION AND CLOSURE ANALYSIS
=====================================================

1. OVERVIEW
-----------

This package provides MATLAB scripts for synthetic network generation,
site-percolation simulations, theoretical threshold calculations,
closure-related diagnostics, and plotting.

The plotting scripts contain embedded summary data and can regenerate
plots without repeating the underlying computations. Reproducing the
numerical analyses additionally requires the corresponding network
edge lists and experiment-specific parameter settings.


2. SOFTWARE REQUIREMENTS
------------------------

The code uses MATLAB functions including graph, degree, conncomp, and
readmatrix. Parallel Computing Toolbox is required for code paths that
use parfor or explicitly create a parallel pool.

Tested environment:
- MATLAB release: [insert tested release]
- Operating system: [insert operating system]
- Required toolboxes: [confirm required toolboxes]

No separate compilation step is required. Any external helper functions
referenced by the scripts must be included on the MATLAB path.


3. FILE DESCRIPTIONS
--------------------

randomk4_m2cli_transS2motif.m
    Generates a random regular base graph, constructs motifs on its
    edges, and converts a specified fraction of motif units. Exports
    the resulting network as an edge list.

simu_yigan.m
    Performs independently resampled site-percolation simulations.
    Computes the largest- and second-largest-cluster densities and
    susceptibility. Uses bootstrap resampling to estimate uncertainty
    in the susceptibility-peak location.

q_junheng_vx.m
    Computes theoretical threshold predictions using degree-stratified
    local sampling and a spectral-radius criterion. The implemented
    local construction and numerical solver are specified in the code.

q_junheng_tree_yijie.m
    Provides threshold calculations for the tree-based and first-order
    approximations. The implemented estimators and outputs are
    specified in the code.

edge_fengbi_sampling_S1uv.m
    Estimates a closure-related diagnostic by sampling node pairs
    within first-order closed neighbourhoods. Reports sampling
    uncertainty.

edge_fengbi_sampling_S2uv.m
    Estimates the corresponding diagnostic using second-order
    neighbourhoods. Reports sampling uncertainty.

image_shengcheng.m
    Plots synthetic-network results as a function of the motif-conversion
    fraction using embedded summary data.

GECC2_qc2.m
    Plots comparisons between closure-related diagnostics and
    percolation-threshold results for empirical networks using
    embedded summary data.


4. INPUT NETWORK FORMAT
-----------------------

Network analysis scripts read the edge-list file specified by fname.

Each row should contain two numerical node identifiers representing
an edge. For example:

1 2
1 3
2 4
3 4

Whitespace-delimited text without a header is recommended.

Networks are treated as undirected. Preprocessing includes operations
such as removing self-loops, removing duplicate edges, and remapping
node identifiers.

Important notes:
- An edge list does not explicitly represent isolated nodes.
- Several scripts enable keepLargestComponentOnly by default.
- Check that preprocessing is consistent across the analyses being
  compared and matches the manuscript.
- Set fname separately in each script.
- External network edge lists are not embedded in these MATLAB files.
  They must be supplied separately or obtained from the relevant
  dataset sources.


5. RUNNING THE CODE
-------------------

5.1 Setup

Extract the package and open its directory in MATLAB. Make the required
network files available, edit the parameter section of the relevant
script, and run it from the MATLAB Editor or Command Window.

Most scripts clear the workspace at startup. Save unrelated workspace
variables before running them.

5.2 Synthetic network generation

Run:
    randomk4_m2cli_transS2motif

Main parameters:
    N0                  Number of base-graph nodes.
    baseDegree          Degree of the regular base graph.
    mMin, mMax          Range of motif-unit counts per base edge.
    convertFrac         Fraction of motif units to convert.
    rngSeed             Random seed.
    outEdgeFile_after   Output edge-list filename.

Supplied settings:
    N0 = 1000
    baseDegree = 4
    mMin = 3
    mMax = 8
    convertFrac = 0

Configured output:
    network_after_convert_0.txt

Use different output filenames for different conversion fractions or
network realisations to avoid overwriting previous files.

5.3 Site-percolation simulations

Set fname and run:
    simu_yigan

Main parameters:
    p_list                    Occupation-probability grid.
    nTrials                   Independent trials per probability.
    useParallel               Parallel execution option.
    rngSeed                   Simulation seed parameter.
    nBoot                     Number of bootstrap resamples.
    bootstrapSeed             Bootstrap seed parameter.
    keepLargestComponentOnly  Largest-component restriction.

The probability grid must cover the transition region. Grid spacing
affects the resolution of the estimated peak location.

The supplied settings use 5,000 trials per probability and 2,000
bootstrap resamples. Reduced settings may be used for a preliminary
execution test, but do not reproduce the full numerical experiment.

5.4 Theoretical threshold calculations

Configure each script separately and run the required calculation:
    q_junheng_tree_yijie
    q_junheng_vx

NsampleTotal specifies the total sample budget distributed across
observed positive-degree classes. The supplied value is 1,000,000.

Adjust numWorkers to the available resources. Where applicable, solver
parameters specify the search interval, convergence tolerances, and
maximum number of iterations.

5.5 Closure-related diagnostics

Set fname and run:
    edge_fengbi_sampling_S1uv
    edge_fengbi_sampling_S2uv

Main parameters:
    targetValidSamples   Target number of valid sampled node pairs.
    batchDraw            Candidate draws per batch.
    maxTotalDraw         Maximum number of candidate draws.
    numWorkers           Parallel worker count.
    rngSeed              Random seed parameter.
    outFile              Output MAT-file name.

Both scripts target 100,000 valid samples in the supplied configuration.

The local flag described in the scripts measures disagreement between
neighbourhood intersections. A larger flag indicates a larger local
closure deficit. Its relationship to any complementary closure
coefficient should follow the definitions in the manuscript.

Configured output files:
    sampling_uv_S1_newFlag_result.mat
    sampling_uv_newFlag_result.mat

Change outFile when analysing multiple networks to avoid overwriting
previous results.

5.6 Plotting

Run:
    image_shengcheng
    GECC2_qc2

These scripts use embedded numerical arrays. Network edge lists are
not required to plot those arrays.

Newly computed results are not imported automatically. Update the
arrays or adapt the scripts to load saved results when plotting a
new analysis.


6. RECOMMENDED WORKFLOW
-----------------------

For synthetic networks:
1. Generate the networks for the required conversion fractions.
2. Run site-percolation simulations.
3. Compute theoretical threshold predictions.
4. Estimate closure-related diagnostics.
5. Compile the results and update plotting data if necessary.
6. Run the synthetic-network plotting script.

For empirical networks:
1. Obtain the datasets and prepare the edge lists.
2. Verify preprocessing against the manuscript.
3. Run simulations, threshold calculations, and closure analyses.
4. Compile the results and update plotting data if necessary.
5. Run the empirical-network plotting script.

The scripts currently use different example input filenames, including
minnesota.txt, us_roads_DC.txt, and urban_vienna.txt. They must be
configured individually and do not form an automated end-to-end run.


7. RANDOMNESS AND REPRODUCIBILITY
--------------------------------

Network generation, simulations, and local sampling involve randomness.

Several scripts expose explicit seed parameters. However,
q_junheng_vx.m and q_junheng_tree_yijie.m currently use:

    rng('shuffle');

Repeated executions may therefore produce different estimates.

For controlled future runs, a fixed client-side seed can be used, for
example:

    rng(20260429, 'twister');

This example does not specify the seed used for previously reported
results. A fixed client-side seed alone does not necessarily control
random operations on parallel workers. Worker streams or
iteration-specific seeds must also be controlled where relevant.

Retain the input networks, parameter settings, preprocessing choices,
seed information, and numerical outputs for each reported experiment.

Numerical differences may arise from stochastic sampling, MATLAB
versions, hardware, and parallel execution settings.


8. COMPUTATIONAL CONSIDERATIONS
-------------------------------

Runtime and memory use depend on network size, neighbourhood density,
sample counts, probability-grid resolution, and worker count.

- Dense second-order neighbourhoods can require substantial memory.
- Increasing worker count may increase memory consumption.
- Fine percolation scans with many trials can be time-consuming.
- Test with reduced settings before starting a full analysis.

Record representative runtimes and hardware specifications with the
final code release.


9. DATA DOCUMENTATION AND CITATION
----------------------------------

Embedded plotting data permit replotting but do not replace the network
inputs and computation records needed to reproduce the analyses.

Accompany the code with network data or access instructions,
experiment-specific parameters, a mapping to manuscript figures and
tables, and definitions of plotted uncertainty measures.

Third-party datasets remain subject to their original licences and
attribution requirements.

When using this code, cite the associated manuscript and the original
sources of the datasets used.