# Security policy

## Supported scope

foldbench processes local prediction bundles, manifests, JSON/CSV inputs, and
generated reports. It does not execute structure-prediction models. Relevant
security surfaces include manifest verification, parsing of untrusted artifacts,
path handling, and HTML report rendering.

## Reporting a vulnerability

Use GitHub's private vulnerability reporting channel:

https://github.com/0G-Bhqc/foldbench/security/advisories/new

If unavailable, open a minimal public issue asking for a private contact route,
without sensitive details.

Include the affected version or commit, impact, a minimal synthetic bundle, and
expected versus actual behavior. Do not include credentials, private datasets,
or unpublished research artifacts. Please allow time for investigation and
remediation before public disclosure; no formal response-time SLA is currently
promised.
