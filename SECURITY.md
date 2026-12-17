# Security Policy

## Supported Versions

enzyme-kinetics is alpha software. Only the latest release gets security fixes.

| Version | Supported |
|---------|-----------|
| 0.1.x   | Yes       |
| < 0.1   | No        |

## Reporting a Vulnerability

Report vulnerabilities privately through GitHub's
[private vulnerability reporting](https://github.com/kdewhitt/enzyme_kinetics/security/advisories/new).
Keep vulnerability details out of public issues, pull requests, and discussions.

Include:

- the affected version (`uv pip show enzyme-kinetics`) and Python version,
- the command or API call that triggers the problem,
- a minimal input file that reproduces it, with any real lab data removed, and
- what you expected and what happened.

You can expect an acknowledgement within 7 days and an assessment within 30 days. If the report
is confirmed, a fix ships in the next patch release and the advisory credits you unless you ask
otherwise.

## Scope

enzyme-kinetics is a local command-line tool and library. It makes no network connections, runs
no subprocesses, and evaluates no code from its inputs. What it does touch:

- **Input files:** it reads PeakAnalyzer CSVs with `pandas.read_csv` and saved calibrations with
  `json.loads`. It does not unpickle or evaluate anything.
- **Output files:** `analyze` writes CSVs and PNG plots into the directory you name through
  `forks.filenames.PathBuilder`, which sanitizes file stems and tags, avoids Windows reserved
  device names, and versions colliding names (`_v2`, `_v3`, …) unless you pass `--overwrite`.
  `calibrate` writes its report and plot to the path you give and overwrites an existing file
  there.
- **Logs:** the CLI writes a rotating DEBUG log to `logs/enzyme_kinetics.log`, which can include
  input paths and peak data. Treat it as you would the input files.

In scope:

- writing outside the chosen output path, or `analyze` overwriting a file without
  `--overwrite`,
- code execution or resource exhaustion triggered by a crafted input file,
- vulnerabilities in how the package calls its dependencies.

Out of scope:

- vulnerabilities in dependencies themselves (numpy, pandas, scipy, matplotlib, pydantic, and
  others): report those upstream,
- scientifically wrong results from valid input: open a regular issue,
- attacks that require the attacker to already run commands as your user.
