# Score everything in advance: prepared, not yet run

Written on 6 December 2026. Nothing below is a result. The job has not met the real lookup service yet.

## In plain words

- The job looks up every possible single-letter change in NF1's coding exons and in the 20 bases either
  side of each exon. Three changes per base. It does this once and stores the answers.
- Each change is then classed by the tool's own rules, the same functions the report uses. No rule or
  cut-off lives in the job.
- It needs the Ensembl service, so it runs on the Mac: double-click `run_saturation.command`.
- It was built and rehearsed in the workspace against a stand-in service. The first real run is the test.

## How many, how long, how big

| | 20 bases either side (default) | 50 bases either side |
|---|---|---|
| Windows (one per coding exon) | 58 | 58 |
| Bases | 10,840 | 14,320 |
| Single-letter changes | 32,520 | 42,960 |
| Requests of 100 | 326 | 430 |
| Time at the measured pace | about 45 minutes | about 1 hour |
| Stored answers, compressed | about 33 MB | about 43 MB |
| The table | about 14 MB | about 18 MB |

What these numbers rest on:

- 58 windows and 10,840 bases are what the Mac printed for NF1 on 6 December 2026
  (`data/panel/benign_controls_console.txt`). The job uses the same window function and prints its own
  count when it starts.
- The 50-base column was worked out in the workspace from the stored answers, with the job's own window
  function. The shortest stretch between two coding exons is 120 bases, so no two windows merge.
  `python -m nf1study.saturation --plan-only` prints the exact figures from Ensembl on the Mac.
- Pace: the benign-control run on the Mac that night sent the same kind of request 31 times in a row,
  100 changes each, 7.9 seconds per request on average (5 to 16). The estimate assumes the service
  keeps that pace. It can be slower when the service is busy. After the first requests the job prints
  its own estimate.
- Size: the 3,069 answers stored that night take 12 KB each. Written 100 to a compressed file, as this
  job stores them, they shrink about twelve-fold. One table row takes about 420 bytes.
- SPRED1 is much smaller: 1,615 bases in 7 windows (same console file), 4,845 changes, about 7 minutes.

Why 20 and not 50: 20 is the window the benign-control test already used, so the two tables can be
compared change for change. Going to 50 adds 10,440 changes and about 14 minutes. It can be done later
without repeating anything: stored answers are never asked again, whatever the window.

## What the job writes

Everything goes into `data/saturation/`.

| File | What it is |
|---|---|
| `saturation_NF1.csv` | One row per change: genomic name, c. and p. names on both transcripts, consequence, AlphaMissense score, the four SpliceAI scores, gnomAD frequencies, the ClinVar entry for that allele, then the tool's class before and after the frequency rule, the splicing call, flags and evidence codes |
| `saturation_NF1_summary.json` | Counts by class, by consequence and by evidence code; how many of all possible changes each rule calls; agreement with earlier lookups |
| `saturation_NF1_missense_matrix.csv` | One row per residue and amino-acid swap: the data for a gene-wide map |
| `NF1/raw/batch_00001.json.gz` and so on | The raw answers, about 100 per file |
| `NF1/plan_flank20.json` | Exon coordinates and reference letters as fetched from Ensembl |
| `NF1/progress.json` | How far the run is; readable while it runs |
| `saturation_console.txt` | Everything the job printed; every start is added at the end |

While answers are still missing the table and summary carry `_partial` in their names.

## What it is for

1. Instant reports. A single-letter change that is in the table needs no lookup. The functions for this
   exist and are tested (`saturation.index`, `saturation.as_flat`). The report does not use them yet;
   that is a small separate change.
2. A gene-wide map: every residue against every swap a single-letter change can make.
3. Counts for the paper: of all possible changes, how many each rule calls. For example how many the
   0.5 splicing cut-off calls, how many more the exon-edge rule would add, how many missense changes
   fall in each ClinGen band.

## What it cannot do

- Insertions and deletions are not single-letter changes. They are outside the table.
- Deep-intron bases are outside the windows. A change such as c.1260+1604A>G still needs its own lookup.
- For any gene other than NF1 the rules are carried over as they are. The frequency limit and the
  wording of the evidence codes are NF1's. The summary says so in `rules_note`.
- A missense change the service returns without an AlphaMissense score is classed OTHER by the existing
  rule, with a flag. The summary counts these and says in which windows they lie.

## Before anything from it is made public

- The table and the raw answers hold SpliceAI scores. SpliceAI's precomputed scores are free for
  academic and not-for-profit use only. Keep `data/saturation/` out of the public repository unless
  redistribution is cleared. The job writes a `NOTICE.txt` into the folder that says this.
- They also hold AlphaMissense scores. The main session must read AlphaMissense's licence terms before
  any public release. The terms were not checked here and are not stated here.
- `data/saturation/` is not yet on the repository's ignore list. Add it before any upload.

## How to run it, stop it, continue it

- Double-click `run_saturation.command`. Step 1 is a trial of about 220 changes: 200 spread over the
  gene plus the 17 single-letter changes of the known-answer panel that lie inside the windows. It takes
  a minute or two. If the trial does not pass, the full run is not started.
- Step 2 is the full run. Every answer is stored as soon as it arrives.
- Stopping is safe at any time: close the window or press Ctrl-C. Double-click again and it continues.
  Nothing is asked twice. Nothing stored is ever deleted.
- The Mac is kept awake while it runs.
- SPRED1: `bash run_saturation.command SPRED1`. A gene that is not configured takes its transcript from
  Ensembl when the job runs (`--gene LZTR1`), or from `--transcript`.
- Wider window: `PYTHONPATH=src .venv/bin/python -m nf1study.saturation --flank 50`.
- `--table-only` rebuilds the table from the stored answers without internet.
- The last line always says what happened: FINISHED, TRIAL FINISHED or STOPPED with the reason.
  Exit code 0 is finished, 2 is stopped and can be continued, 3 is finished but some values differ from
  earlier lookups.

## What protects the run

- Before any lookup, the reference letters fetched for the windows are compared with the 3,069 changes
  looked up earlier. One disagreement stops the job.
- The trial and the finished table are compared with the stored known-answer panel and with the
  benign-control table. A difference is reported as CHECK FAILED.
- One request that gets no answer does not stop the run. The job asks again for a name that was answered
  before. If that fails too, the service is down: the job stops cleanly and continues at the next start.
  If it works, the failed request is cut in half until the name at fault stands alone. That name becomes
  a row that says so. This is what stopped the bulk scoring on 6 December 2026.
- A request the service refuses is cut in half the same way.
- More than 60 failed requests in one run stop it. A service that fails that often is better left alone
  for a while. The next start continues.
- Answers that come back without any SpliceAI score are not stored. Five requests in a row with missense
  changes and no AlphaMissense score at all stop the run, and none of the five is stored. A shorter
  stretch is stored, because a part of a gene may truly lack the score.
- A second start while a run is still working is refused.

## What was checked here, and what only the first real run can show

Checked in the workspace, without the real service:

- The tests in `tests/test_saturation.py` (33 when this was written) on a made-up gene, including the real
  request code against a small web server inside the test.
- One full-size rehearsal against a stand-in service on the workspace machine: real stored answers where
  they exist (3,069 controls and the panel), fillers elsewhere. 32,520 changes; the run was killed once,
  interrupted once and continued each time; one name was made to time out and one to be refused. Result:
  32,520 rows, no name stored twice, two rows without an answer, 3,069 of 3,069 control rows and 17 of
  17 panel rows identical to the earlier lookups. The fillers were thrown away with the rehearsal.

Not verified, because the workspace cannot reach Ensembl:

- The address for reference letters, `/sequence/region/human/<chr>:<start>..<end>:1`, and the shape of
  its answer. The job checks the shape, tries a second spelling, and stops before any lookup if neither
  works.
- The address used only for a gene that is not configured, `/lookup/symbol/homo_sapiens/<symbol>`.
- Whether the service is as fast for changes nobody has reported as for the known ones measured.
- Whether AlphaMissense scores come back for the exon that only the longer transcript has.

## Files

- `src/nf1study/saturation.py`, `tests/test_saturation.py`
- `run_saturation.command`
- this file
