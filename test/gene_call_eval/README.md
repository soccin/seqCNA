# Gene-call evaluation scripts

The scripts behind `docs/eval/2026-12-02_gene_call_evaluation.md`:
seqCNA calls scored against clinical MSK-IMPACT calls. They are kept as
a record and do not run as they are here. They ran from one flat scratch
folder (`WDIR` in the job scripts) with paths fixed for that run. No
data is included: the inputs and outputs held tumor IDs.

| Folder | Contents |
|---|---|
| `1_clinical/` | Clinical gene calls for the run tumors, panel gene map |
| `2_baseline/` | Candidate baseline (centering) rules |
| `3_scorer/` | Per-gene features, settings sweeps, bootstrap, normal choice |
| `4_rules/` | Final AMP and DEL rules, SetB validation |
| `5_pipeline/` | Reruns with the new code, scoring of the pipeline tables, report numbers |
| `6_missed/` | Why clinical calls are missed |

`run*.sh` are the sbatch jobs; `waitJob.sh` waits for jobs.
`getClinical.R` needs `CLIN_DIR` and `ID_KEY` in the environment.
