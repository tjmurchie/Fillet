---
name: Bug report
about: Report a bug or unexpected behaviour in Fillet
title: '[BUG] '
labels: bug
assignees: ''
---

**Fillet version**
Output of `fillet --version`:

**What happened?**
A clear description of what went wrong. Include any on-screen error messages.

**Steps to reproduce**
1. 
2. 
3. 

**Expected behaviour**
What you expected to happen.

**Pipeline stage or component**
- [ ] Stage 0: Preprocessing
- [ ] Stage 1: Screening (KrakenUniq)
- [ ] Stage 2: DB build
- [ ] Stage 3: Alignment
- [ ] Stage 4: Classification
- [ ] GUI — tree / inspection
- [ ] GUI — loading / opening file
- [ ] CLI command (specify):
- [ ] Other (specify):

**Bug report file (GUI users)**
If the bug is in the GUI, please use **Help → Report a Bug** to generate a
`fillet_bugreport_*.txt` file and attach it here. This includes your session
log, crash report (if any), and system information automatically.

**Command / log excerpt (CLI users)**
```bash
fillet metagenome ...
```
```
paste relevant log lines here
```

**Input details**
- Read count (approximate):
- Platform (NextSeq / HiSeq / etc.):
- Damage mode used:
- Reference mode used:

**OS and Python version**
```
uname -a
python --version
fillet --version
```
