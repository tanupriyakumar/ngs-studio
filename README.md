# ngsflow
BCL Convert -> PEAR -> cutadapt -> exact-match library counts, as dependent Slurm jobs driven by one `project.yaml`.

    ./ngsflow-run init myproj/            # writes myproj/project.yaml (set slurm.account!)
    ./ngsflow-run run myproj/project.yaml --dry-run
    ./ngsflow-run run myproj/project.yaml # submits bcl_convert -> merge[array] -> count[array] -> summary
    ./ngsflow-run status myproj/project.yaml

Already have FASTQs? Delete the `bcl_convert:` block and point `fastq_dir` at them.
Re-run part of it: `--stages merge,count,summary`.
Outputs in `<project dir>/ngsflow_out/`: `qc_summary.tsv`, `count_matrix.csv`, `renamed_counts/`, `counts/`, `logs/`.
Needs: python3 + pyyaml on the submit side; pear + cutadapt on the compute side (set `tools:` / `tools.env_setup`).
