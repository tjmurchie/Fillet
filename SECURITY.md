# Security policy

## Supported versions

Security fixes are made to the latest released version of Fillet (currently the 1.1.x series). Older releases are not patched;
please upgrade to the latest release.

| Version | Supported |
| ------- | --------- |
| 1.1.x   | Yes       |
| < 1.1   | No        |

## Reporting a vulnerability

Please do not open a public issue for a security problem.

Report it privately with GitHub's private vulnerability reporting: open the repository's **Security** tab, choose
**Report a vulnerability**, and describe the problem (affected version, what you did, what happened, and, if you can, a
minimal example). This creates a private security advisory that only you and the maintainer can see. You can also
send a report by email to tyler.murchie@hakai.org.

You can expect an acknowledgement as soon as the maintainer is able to respond. Once a fix is available, the advisory is
published together with a release that contains the fix.

## Scope

Fillet is a command-line and desktop analysis tool that reads sequencing data and local databases and runs external
bioinformatics programs (LAST, BLAST+, fastp, KrakenUniq, samtools) on your own machine. Reports about unsafe handling of
untrusted input files or archives, or about the way Fillet starts external programs, are in scope. Problems in those external
programs themselves should be reported to their own projects.
