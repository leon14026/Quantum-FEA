# Execution guide (Cursor, 4 cores)

How to run the frozen experiment, resume it and move it to another machine. Nothing here may run on evaluation cases until the protocol is frozen and the evaluation authorization exists (step 6). The runner checks this before it spends any compute.

## 0. Environment

```
git clone https://github.com/leon14026/Quantum-FEA && cd Quantum-FEA
git checkout <frozen tag>
python3.13 -m venv .venv && . .venv/bin/activate
pip install -r requirements-lock.txt        # exact versions of the Phase 0 machine
python -m pytest -q                         # 314 tests, about 85 s on 2 cores; every test must pass
python scripts/run_experiment.py resources  # CPUs seen (affinity, cgroup quota), memory, chosen workers
```

- **Gurobi.** The restricted pip licence covers every model here. Set `execution.licences_config.gurobi.max_concurrent` in the config to the number of concurrent Gurobi processes the licence allows before freezing. Slots are files in the campaign, shared by every runner.
- **Threads.** Workers set OMP/MKL/OpenBLAS threads to 1, SQA runs with `num_threads = 1`, and Gurobi uses 1 thread.
- **Durable storage.** Decide the remote (see O6 in `docs/protocol-freeze-proposal.md`; a private repository is recommended) and check that this environment can push to it:
  ```
  git ls-remote <remote>        # must succeed with write credentials
  ```
- **Never assume the workspace survives.** Sync after every session (below).

## 1. Campaign commands

```
python scripts/run_experiment.py counts                                   # job counts from the config
python scripts/run_experiment.py init --campaign NAME --experiment EXP [--experiment EXP2] [--record REC]
python scripts/run_experiment.py run  --campaign-dir results/campaigns/NAME [--record REC] \
       --workers 4 --window 7200 --margin 60 --sync-remote <remote>
python scripts/run_experiment.py status --campaign-dir results/campaigns/NAME --config <config>
python scripts/check_progress.py results/campaigns/NAME                    # read-only audit; exit 0 only when complete
python scripts/run_experiment.py sync    --campaign-dir results/campaigns/NAME --remote <remote>
python scripts/run_experiment.py restore --campaign-dir results/campaigns/NAME --remote <remote> --branch results/NAME
```

- **Strict window.** A `run` command ends within `--window` seconds (≤ 7,200) of its start, shutdown and sync included.
  - **Reserve.** The last `--margin` seconds (default 60) are reserved for shutdown. With `--sync-remote`, `--sync-reserve` seconds (default 300) are reserved as well.
  - **Hard stop.** The hard stop is at window − reserve. A job starts only if its expected time (for certification, its 630 s maximum) ends before then.
  - **At the hard stop.** Jobs still running are terminated and stay pending, never counted as failures.
  - **Late sync.** A sync that cannot finish in its reserve is deferred to the next session without touching local results.
  - **Record.** Each session records its length, shutdown time and any window overrun.
- **Stop early.** `Ctrl-C` or `kill -TERM <pid>` stops dispatching; running jobs finish and are saved.
- **Exit codes.** 0 = campaign complete; 3 = not yet complete (window ended, stopped, jobs held by another runner, or retries exhausted). Run again to continue.
- **Resume** is the same `run` command. Finished results are never redone. Corrupted or partial files are quarantined and redone, and claims left by a dead process are released.
- **Concurrency.** Two runners on one campaign never run the same job, because claim files are created exclusively. One runner with 4 workers is the normal setup.
- **Failures** are written to `failures/` with the traceback and retried up to `--max-retries` (default 2). Exhausted jobs are listed by `status`, never skipped silently.
- **Integrity.** Each result records the config, job-list and calibration-record SHA-256 and its own content hash. A run with a different config or record is refused.
- **Smoke campaigns.** `--filter`, `--override` and `--limit` mark a campaign as smoke. Its results can never feed the calibration record.

## 2–5. Calibration (pilots, after the freeze)

| Step | Command | Jobs | Expected wall time (4 workers) |
| --- | --- | --- | --- |
| 2. Calibration | `init --campaign calibration --experiment calibration`, then `run` until complete | 22,188: 21,120 annealing, 1,056 encoded minima, 12 references | 3.7 h expected (1.8–14.1 h) |
| 3. Record, stage 1 | `python scripts/build_calibration_record.py calibration --campaign-dir results/campaigns/calibration --out records/calibration-stage1.json` | | seconds |
| 4. Runtime matching | `init --campaign runtime-matching --experiment runtime_matching --record records/calibration-stage1.json`, then `run --record ...` on the **same machine as the evaluation** | 540: 480 annealing, 60 local search | 0.1 h (≤ 0.3 h) |
| 5. Final record | `python scripts/build_calibration_record.py final --record records/calibration-stage1.json --matching-dir results/campaigns/runtime-matching --out records/calibration-record.json` | | seconds |

Commit both records. Then record the final record's SHA-256 (`sha256sum records/calibration-record.json`) next to the config hash in EXPERIMENT_PROTOCOL.md.

## 6. Evaluation authorization (owner)

```json
{"config_sha256": "<sha256 of the frozen config>",
 "calibration_record_sha256": "<sha256 of records/calibration-record.json>",
 "authorized_by": "<owner>", "date": "<date>", "scope": "evaluation campaigns of v1.0"}
```

Commit it as `authorizations/evaluation.json`. Evaluation jobs check all three conditions: the config is FROZEN, this file exists, and both hashes match. The check runs once before dispatch and again inside each worker.

## 7–10. Evaluation, in this order

| Step | Campaign (`--experiment`) | Jobs | Wall time, 4 workers: expected (range) | Notes |
| --- | --- | --- | --- | --- |
| 7 | `main`, then `showcase` | 22,140 + 1,134 | 3.5 h (1.6–13.1 h) | annealers, random sampling, LS-A, LS-B (needs the final record), references, encoded minima |
| 8 | `schedule_check`, `penalty_sensitivity`, `slack_precision_sweep`, `band_tolerance_sensitivity`, `q3_controls` | 9,168 | 2.0 h (0.9–7.6 h) | sensitivity subset only |
| 9a | `quantization_noise --types perturbed_anneal` | 15,840 | 2.8 h (1.3–10.7 h) | simulated coefficient perturbations |
| 9b | `quantization_noise --types perturbed_certification` | 324 | 0.8 h (0.2–17.2 h) | a job can take up to 630 s (2 models × 300 s cumulative + overheads); the runner starts one only when that fits before the hard stop |
| 10 | `embedding` | 288 | 1.1 h (0.2–3.0 h) | each bounded by its 60 s timeout |

`--types` splits an experiment into complete parts with the same job ids. It is not a smoke campaign, and the manifest records the part. The ranges above are the budget's optimistic and conservative scenarios, including overhead.

Expected totals: 71,622 jobs, 42.5 CPU-h, about 14 h of wall time on 4 workers and 8 sessions of 2 h. The full range is 6.1–66.1 h, as computed in `docs/computational-budget.md`.

After every session:

```
python scripts/run_experiment.py sync --campaign-dir results/campaigns/NAME --remote <remote>
python scripts/check_progress.py results/campaigns/NAME
```

Analysis starts only when every campaign's audit reports complete (or its gaps are documented: exhausted failures are listed, never imputed).

## Moving to another machine (fallback)

1. On the new machine, do step 0 with the same frozen tag and `requirements-lock.txt`.
2. Run `restore --campaign-dir results/campaigns/NAME --remote <remote> --branch results/NAME`. Every stored result is verified against its content hash before it is restored.
3. Continue with `run`. Jobs already stored are skipped, and the rest proceed.
4. **Runtime-matched comparisons need consistent hardware.** If the main campaign changes machines, LS-B budgets stay as frozen, because they are evaluation counts and do not depend on the machine. Annealer wall times from different hosts must not be compared, and each record names its host. If the runtime-matching campaign itself would run on a different machine from the evaluation, the record builder flags mixed hosts and the record is unusable for the freeze.

## What the runner records

- **Per result:** the job (with seed), payload, timings (wall and CPU), worker PID, runner ID, host, attempt number, config / job-list / record SHA-256 and the content hash.
- **Per session** (`sessions/`): resources detected, workers, Gurobi slots, git commit, hardware and package versions, window, shutdown reserve, hard stop, session length, shutdown time, window overrun, jobs terminated at the hard stop, exit reason, counts.
- **`progress.json`:** completed, remaining, rate and ETA, updated after every job.
