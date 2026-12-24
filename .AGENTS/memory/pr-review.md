# MkPrime — Codex review of PRs

Riskier PRs go to a **local** Codex session before Claude's own adversarial
review. Codex is another model family and has not seen Claude's conclusions, so
it can catch what Claude rationalised. Not `@codex review`, which sees only the
repository and cannot run R.

## Which PRs

Any PR that touches `src/`, `inst/include/MkPrime/`, inference semantics
(likelihood, priors, proposals, adaptation, stopping rules) or a default.
Everything else (docs, tests, CI, `dev/`) follows the normal review. PRs already
open when this rule landed join only if someone adds the label.

## The sequence

1. **Author** opens a **draft** PR: linted, tested, the smallest coherent diff,
   with the [brief](#the-brief) in its body. Add `attn-codex` and end the turn;
   do not poll.
2. **Codex** [claims](#claiming) it, reviews with the `adversarial-pr-review`
   skill, adds `attn-claude`, then posts its [findings](#findings).
3. **Author** claims `attn-claude`, answers every finding with a
   [disposition](#dispositions), and only then runs `external-reviewer`. If the
   authoring session has gone, any Claude session may take its place.
4. Re-add `attn-codex` after a material fix or design change, or to have a
   disputed blocker rechecked. Say in the claim record what needs checking.
5. With no `attn-*` label and no open blocker, mark the PR ready and request
   `ms609`'s review. The maintainer may accept a remaining risk; agents may not.

The PR stays in draft until step 5, and GitHub will not merge a draft. Only the
maintainer merges.

## Who picks it up

No scheduled sweep watches these labels, so say in your final message that the
PR is waiting for Codex; the maintainer starts that session. Keep the authoring
session until its PR is ready: archiving it leaves nobody to answer Codex.

```bash
gh pr list --label attn-codex     # Codex's queue
gh pr list --label attn-claude    # Claude's queue
```

## The brief

- what the change does and why, with `Fixes #N`
- the design chosen, and the alternatives rejected, with reasons
- checks run, and their limits
- the decision most wanting challenge

Leave out Claude's own review conclusions.

## Claiming

`attn-codex` waits on Codex, `attn-claude` on Claude. Both post as
`ms609-agent`, using `CLAUDE_GH_TOKEN` per command as in `AGENTS.md`, so every
post opens `**Codex** (<model>)` or `**Claude** (<model>)`.

Claim by removing your label, **before reading anything else**:

```bash
GH_TOKEN="$TOKEN" gh api -X DELETE repos/agent-issues/MkPrime/issues/<N>/labels/attn-codex
```

Hand over by adding the other label:

```bash
GH_TOKEN="$TOKEN" gh api -X POST repos/agent-issues/MkPrime/issues/<N>/labels -f 'labels[]=attn-claude'
```

A successful removal means it is yours; a 404 means another session has it, so
leave it alone. `gh pr edit` fails on this repo, for adding and removing alike.

Then post the **claim record**, `**Codex** (<model>) claimed this for <head SHA>`,
and keep its id. It is the turn's only top-level comment: end the turn by
editing it into the summary or hand-off.

```bash
GH_TOKEN="$TOKEN" gh api -X PATCH repos/agent-issues/MkPrime/issues/comments/<id> -F body=@summary.md
```

If you must stop early, re-add your label and say in the record where you got
to. A record still reading `claimed this for` after six hours, on a PR with no
`attn-*` label and no later post from that model, is dead: re-add its label.

## Findings

Pin the head SHA and comparison base, and re-read them before posting; if they
moved, review the delta. Edit the claim record into a numbered list of every
finding, opening `**Codex** (<model>, reviewing <head SHA> against <base>)`.

Then post one review thread per finding, because plain comments do not wake the
authoring session:

| Finding | Post as |
|---|---|
| on a line inside a diff hunk | an inline comment |
| elsewhere in a changed file | a file-level comment on that file |
| in an untouched file | a file-level comment on the changed file it bears on, naming the true `file:line` |
| none at all | one file-level comment, `No findings`, on the central changed file |

```bash
# file-level, one call each
GH_TOKEN="$TOKEN" gh api -X POST repos/agent-issues/MkPrime/pulls/<N>/comments \
  -f commit_id=<head SHA> -f path=<changed file> -f subject_type=file -F body=@finding.md
# all inline comments, as one review
GH_TOKEN="$TOKEN" gh api -X POST repos/agent-issues/MkPrime/pulls/<N>/reviews --input review.json
# {"commit_id": "<head SHA>", "event": "COMMENT",
#  "comments": [{"path": "...", "line": 42, "side": "RIGHT", "body": "..."}]}
```

One bad anchor fails the whole review with a 422: move that comment to file
level and retry.

## Dispositions

Reply in each thread, naming the reviewed head SHA:

| Disposition | Must carry |
|---|---|
| **fixed** | the commit SHA, and the test or check that shows it |
| **disputed** | a trace, a derivation or a test result |
| **deferred** | the issue it moved to, and who decided |

```bash
GH_TOKEN="$TOKEN" gh api -X POST repos/agent-issues/MkPrime/pulls/<N>/comments/<comment id>/replies -F body=@reply.md
```

Resolve a thread once it is settled. A disputed blocker stays open until Codex
rechecks it or the maintainer accepts the risk.

```bash
gh api graphql -F n=<N> -f query='query($n:Int!){repository(owner:"agent-issues",name:"MkPrime"){
  pullRequest(number:$n){reviewThreads(first:100){nodes{id isResolved comments(first:1){nodes{databaseId}}}}}}}'
GH_TOKEN="$TOKEN" gh api graphql -f t=<thread id> -f query='mutation($t:ID!){
  resolveReviewThread(input:{threadId:$t}){thread{isResolved}}}'
```
