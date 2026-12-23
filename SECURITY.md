# Security policy

## Reporting a vulnerability

Report security problems privately, through GitHub's private vulnerability reporting:
open the repository's **Security** tab and choose **Report a vulnerability**
(<https://github.com/ycourtney/rebveal/security/advisories/new>).

If that page isn't available to you (private reporting may not be switched on yet), open
a public issue that says only that you have a security report and asks for a private
contact. Leave out every detail of the problem.

Please don't describe a security problem in a public issue.

Include the rebveal version (`rebveal --version`), what you did, and what happened.

## Supported versions

Fixes go into the latest release only.

## Scope

rebveal is a command-line tool that reads files you give it and runs `STAR`, `samtools`,
`gzip` and `pigz` as subprocesses. Things we'd want to hear about:

- a crafted input file (FASTQ, BAM, config, metadata CSV) that makes rebveal run a command
  or write outside its output directory
- `rebveal fetch-index` accepting a download that doesn't match its checksums
- a dependency with a known vulnerability that rebveal's use of it exposes

One thing to know: rebveal's count files are Python pickles. Loading a pickle runs code,
so only load count files you built yourself or got from someone you trust.

## Patient data

Don't put patient identifiers or raw patient data in an issue, a pull request or a
vulnerability report. If you find any in this repository, report it through the private
channel above.
