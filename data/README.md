# Road inputs

For a self-contained run, use smoke.py at the repository root. It generates a DIMACS-format graph in temporary storage and removes it after the test.

For local experiments, obtain distance-weighted road graphs and coordinates from https://www.diag.uniroma1.it/~challenge9/download.shtml . Extract the files outside version control. The full Windows pipeline expects paths like the following for NY.

    data/USA-road-NY/USA-road-d.NY.gr
    data/USA-road-NY/USA-road-d.NY.co

Replace NY in both places with BAY, COL, FLA, LKS, EUS or CTR. Use the distance version, not travel times. Rename the coordinate file if required by your configuration. Do not commit raw inputs, generated indexes or results.
