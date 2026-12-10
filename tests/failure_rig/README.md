# Failure-model stub rig

Stub runs of the WGS workflow with fake tool binaries, for the branch-isolation scenarios of
the Genesus failure model (`pacbio_build/design/FAILURE_MODEL.md` 3.1.4).

```bash
tests/failure_rig/run_fail_matrix.sh "$PWD"            # every scenario
tests/failure_rig/run_fail_matrix.sh "$PWD" sawfish nosv  # some
tests/failure_rig/run_stub.sh "$PWD" <tag> [nextflow args]  # one stub run
```

Each scenario checks the exit code and the rows of `out/pipeline_info/S1.branch_status.tsv`.
`NXF_HOME` is `tests/failure_rig/home` (Nextflow 25.10.4 is fetched there on first use); runs go
to `tests/failure_rig/runs/<tag>`. Both are ignored by git.

Forcing a failure: set `FAKE_FAIL=<process regex>` (see `stub.config`): every matching task
exits 1 before its stub runs. A failing binary in `fakebin/` does NOT work: in `-stub` mode the
stub block never calls the tool, and the version capture (`tool --version | sed ...`) takes the
exit status of `sed`, so the failure is masked and the run reports the branch ok.

`-profile k8s` needs a cluster; to check the k8s-only guards locally add
`-process.executor local`, e.g. `--skip_phase true` must stop with the O-F4 error.
