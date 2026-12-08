
# Security Policy

## Supported Versions

This repository is an actively developed 100-day project. Security fixes are made against the latest code on the `main` branch.

| Version | Security support |
| --- | --- |
| Latest code on `main` | Supported |
| Latest tagged release | Best effort, where practical |
| Older releases, snapshots, or forks | Not routinely supported |

Please reproduce a suspected issue against the latest `main` branch before reporting it, unless doing so could expose systems or data to additional risk.

## Reporting a Vulnerability

**Please do not report security vulnerabilities through public GitHub Issues, Discussions, or pull requests.** A public report can expose other users before a fix is available.

Preferred route:

1. Check the repository's **Security** tab for the **Report a vulnerability** option and use GitHub's private vulnerability reporting if it is available.
2. If private reporting is not available, contact the maintainer, **Asif Raza (`@asifverse4`)**, privately using the contact details on the [maintainer's GitHub profile](https://github.com/asifverse4). Do not post exploit details publicly.

Please include as much of the following information as you safely can:

- A concise description of the vulnerability and its potential impact.
- The affected file, tool, package, workflow, commit, or release.
- The operating system, Python version, dependency versions, and relevant external-software versions.
- Clear reproduction steps and a minimal proof of concept, if one can be shared safely.
- Any assumptions or conditions required to reproduce the issue.
- Your preferred way to be credited, if you would like public credit after the issue is resolved.

Do not include real passwords, API keys, access tokens, private research data, personal information, or other secrets in a report. Redact them from logs and example files.

## Scope

This policy covers security vulnerabilities in code and configuration maintained in this repository, including:

- The daily tools and scripts under `days/` and shared utilities under `tools/`.
- The `spectra-kit` package and other first-party packages or applications distributed from this repository.
- Repository-maintained GitHub Actions workflows and automation under `.github/`.
- First-party input handling, file operations, command execution, dependency configuration, and documentation examples where following the example could create a security vulnerability.

The project integrates with, or may provide workflows for, third-party scientific software and libraries such as RDKit, xTB, ORCA, Psi4, and molecular docking or molecular-dynamics tools. Vulnerabilities entirely within those external projects should also be reported to their respective maintainers. However, a vulnerability in this repository's own integration, configuration, or handling of those tools is in scope.

## Out of Scope

The following are not security vulnerabilities by themselves:

- Scientific or numerical inaccuracies, methodological disagreements, or incorrect chemical interpretations without a security impact. Please use a regular GitHub Issue for these.
- Bugs that cause ordinary crashes or unexpected results but do not create a security impact.
- Vulnerabilities in third-party software that are not caused or made exploitable by this repository.
- Requests to support obsolete versions or provide security backports for old snapshots.

This list is not exhaustive. When uncertain, report the concern privately and explain the possible impact.

## Disclosure and Response

Please allow the maintainer a reasonable opportunity to investigate, prepare a fix, and coordinate disclosure before publishing vulnerability details. Do not exploit the issue beyond what is necessary to demonstrate it, access data that is not yours, or disrupt services and systems.

The maintainer will make reasonable efforts to acknowledge valid reports, assess their impact, and communicate the next steps. Response and remediation times depend on the severity, reproducibility, and complexity of the issue; no fixed response-time guarantee or bug bounty is currently offered.

Once a fix or mitigation is available, the maintainer may publish a security advisory with appropriate credit to the reporter, subject to the reporter's preference and coordinated-disclosure considerations.

## Security Expectations for Users

These tools are provided for scientific computing, education, and research. Before running code or workflows:

- Review scripts and commands, especially when using files or code obtained from an untrusted source.
- Do not run the tools with administrator or root privileges unless strictly necessary.
- Use a virtual environment or other isolated environment where practical, and keep Python packages and external scientific software updated.
- Do not commit credentials, private datasets, unpublished research data, or confidential files to the repository.
- Treat molecular structures, spectra, datasets, and other input files from untrusted sources as untrusted data.
- Check external program paths, command-line options, and output locations before running batch workflows.

The repository is not a security certification or a guarantee that every workflow or third-party dependency is free of vulnerabilities.

---

For general bugs, questions, and feature requests, use the repository's [Issues page](https://github.com/asifverse4/100-days-of-computational-chemistry/issues). For security concerns, use the private reporting routes described above.
