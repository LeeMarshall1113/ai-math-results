# The exact size of networks that select the three largest elements

**Status: written proof, no computer search needed for the argument; checked by AI referees and computer search; not yet refereed by a human.**

**Record:** Zenodo, [doi:10.5281/zenodo.25642118](https://doi.org/10.5281/zenodo.25642118) (published 25 December 2026). The paper (`yao-alln.pdf`) and the referee code (`code.zip`, MIT-licensed) are there; this folder holds only the statement.

## Statement

Let U_3(n) be the least number of comparators in a network that moves the three largest of n inputs to three fixed lines, in any order. Then

**U_3(n) = 2n - 6 + ceil(log2(n-2)) for all n >= 4.**

The upper bound is due to Yao, who asked for the exact value. Tomar proved equality for n <= 18 and conjectured it for all n. The lower bound cuts a shortest network just after the first comparator that does not belong to one of two simple types and replaces the part before the cut by a smaller network on fewer inputs.

This supersedes our earlier record on the last-merger bound ([doi:10.5281/zenodo.25500097](https://doi.org/10.5281/zenodo.25500097)), which proved 2n - 6 + floor(log2 n) for n >= 5.

## Check

Download `code.zip` from the Zenodo record and follow its README. The two referee programs (Claude's and a separate Codex session's) are included with their logs.

## AI use

The author directed the research program in which this problem was chosen. OpenAI Codex found the proof. Anthropic Claude wrote this manuscript from it and refereed it; a separate Codex session also refereed it. Both referees ran their own computer checks, included here as code.zip. Neither AI system is an author. The author reviewed the text, approved this version for release and accepts full responsibility for its contents and any errors.
