# Coding Standards

## Code layout and standards

- Follow PEP 8 for code style and formatting as enforced by Flake8 with the provided configuration file at .flake8. Do not use other formatters or linters.
- Organize imports into standard library, third-party, and local modules, separated by a blank line.
- Group related functions and classes together, and order them logically within a module.
- Use descriptive names for variables, functions, and classes, avoiding abbreviations unless widely understood.
- Keep functions and methods short and focused on a single responsibility.
- Use consistent naming conventions for constants, variables, and functions throughout the codebase.
- Ensure that line-endings in edited files are consistent and follow the Unix-style LF convention (the repo is LF-pinned)

## Review

- Check that tests' fixtures and assertions exercise the behavior named by each
  scenario, including failure scenarios.
- Run the repository's complete unit-test command, `python tests/run_tests.py`,
  rather than substituting a narrower pytest invocation. Report the exact command
  and its result in the completion summary.
- When a changed behavior requires real-data integration or another unavailable
  external prerequisite, explicitly report the integration command that was not
  run, the prerequisite that prevented it, and any integration surface that remains
  unverified.
- Check changed behavior for boundary cases and interactions with existing
  behavior, as well as the happy path.
- Classify a failure as pre-existing only after reproducing it on the baseline.
  Report checks that could not be run and baseline claims that could not be
  verified.
