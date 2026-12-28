# Issue tracker: GitHub

Issues and specs live in GitHub Issues for `williamdlees/digby_backend`. Use the `gh` CLI from the repository root.

## Repository access

Before the first issue creation, run `gh repo view --json nameWithOwner` and verify the target. Confirm with the user if it differs from this repository.

If authentication unexpectedly appears absent, check whether `GH_CONFIG_DIR` selects a different configuration from the user's terminal. Use the intended authenticated configuration; keep credentials out of documents and command output.

## Operations

- Create: `gh issue create --title "..." --body-file <file>`.
- Read the full body and comments: `gh issue view <number> --json number,title,body,labels,comments`.
- List: `gh issue list` with explicit state/label filters and bounded JSON output; paginate when needed.
- Comment: `gh issue comment <number> --body-file <file>`.
- Apply/remove labels: `gh issue edit <number> --add-label "..."` or `--remove-label "..."`.
- Close only when requested by the applicable workflow: post the explanation, then `gh issue close <number>`.

Use the actual shell's syntax for commands; use body files for multiline text.

For issues raised during Sandcastle execution, apply `needs-triage`; do not
apply `ready-for-agent` or `ready-for-human`.

## Ticket relationships

Publish approved tickets in dependency order. Use native blocking relationships: `gh issue create --blocked-by <n>,<n>` or `gh issue edit <child> --add-blocked-by <blocker>`.

If the CLI lacks these flags, use `gh api --method POST repos/<owner>/<repo>/issues/<child>/dependencies/blocked_by -F issue_id=<blocker-db-id>`. Retrieve the numeric database ID with `gh api repos/<owner>/<repo>/issues/<n> --jq .id`; it is not the issue number or node ID.

Where native dependencies are unavailable, put references under a `Blocked by` heading in each ticket body. A ticket can start when every blocker is complete.

When tickets originate from an existing issue, link each as a sub-issue using supported CLI flags or `gh api --method POST repos/<owner>/<repo>/issues/<parent>/sub_issues -F sub_issue_id=<child-db-id>`. If sub-issues are unavailable, add `Part of #<parent>` to the child body. Preserve the parent issue's body and state.

## Pull requests as a triage surface

**PRs as a request surface: no.** Change this flag to `yes` if external pull requests should enter the triage request queue.

## Skill routing

- Publish to the issue tracker: create a GitHub issue.
- Fetch a ticket: read its full body and comments.
- Apply a triage role: use the configured label mapping.
