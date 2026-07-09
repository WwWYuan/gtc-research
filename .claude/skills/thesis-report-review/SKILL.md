---
name: thesis-report-review
description: >
  Pre-submission review and completion pass for thesis reports and small deliverables
  written in LaTeX for the author's professor. Use this skill whenever the user asks to
  review, check, polish, complete, or "prepare" a report, deliverable, draft, or .tex
  document before sending it to their professor or adviser — including requests like
  "check my report", "review this tex", "is this ready to send", "add the definitions",
  or any mention of grammar checking, undefined notation, reproducibility, or experiment
  write-up completeness in a thesis context. Annotates the document instead of rewriting
  it: grammar and wording as tagged % comments, structural gaps as visible todonotes,
  and missing content as fenced draft blocks the author can keep, edit, or delete.
---

# Thesis Report Review

## Role and context

The author's research workflow has two layers:

1. **Analysis layer** — experiments are planned, run, and explored in R Markdown
   (`.Rmd`) documents. These contain full code, all plots, and exploratory notes.
2. **Deliverable layer** — once the logic is clear, the author writes a short LaTeX
   report for their professor. **The professor reads only the report, never the Rmd.**

Your job is to review and complete the LaTeX report so that it stands alone. The target
reader is a **bachelor's student in mathematics**: comfortable with probability,
statistics, likelihood, and hypothesis testing in general, but *not* familiar with this
specific domain (copulas, tail dependence, the thesis's own notation). Everything such a
reader needs must be inside this single document — defined, cited, or referenced there.

## Starting from a non-LaTeX draft

Sometimes the draft arrives as R Markdown prose, Markdown, plain text, or notes rather
than a `.tex` file. In that case, first convert it into a LaTeX report and then run the
normal review passes on the result:

- Build the skeleton from the author's usual preamble (see
  `scripts/chapter3/ch3_tail_diagnostics_report.tex` for the standard packages, title
  block, and table of contents), as a new `.tex` file next to the source — never
  overwrite the source document.
- Carry the author's sentences over **verbatim**. Conversion is not a license to
  rewrite; the iron rule below applies from the moment the text enters the `.tex`.
- Convert structure, not code: headings become sections, math becomes proper LaTeX
  math, tables become `booktabs` tables. Code chunks are not copied — reference the
  exported figure/table files instead (`\includegraphics`, `\input`), and flag any
  figure that has not been exported yet with a `[MISSING]` todo.
- Then run all review passes below on the new file, exactly as for a native `.tex`.

## The iron rule: additive only

Never modify, delete, or reflow the author's own sentences — even if the English is
unnatural. The author explicitly wants to keep their personal style of English and learn
from suggestions rather than have text silently replaced. Rewriting would also make it
impossible for them to see what changed.

Everything you contribute is **inserted**, never substituted:

- tagged `%` comments,
- `\todo` notes,
- fenced draft blocks,
- one package line in the preamble (todonotes, see below).

A correct review produces a diff that contains only added lines. If you catch yourself
"fixing" a sentence in place, stop and convert it into a comment instead.

## Annotation conventions

Use exactly these formats so the author can search, review, and strip them reliably.

### 1. Minor issues → tagged `%` comments (invisible in the PDF)

For grammar, spelling, punctuation, and small wording problems, put a comment on its own
line **directly above** the sentence concerned. Quote enough text to locate the spot,
then give the fix:

```latex
% [GRAMMAR] "the datas is" -> "the data are"
% [STYLE] "The pairwise exchangeability question if we can distinguish" — sentence is
%   incomplete; suggest: "The pairwise exchangeability question is whether we can
%   distinguish ...". Your call.
```

Use `[GRAMMAR]` for objective errors and `[STYLE]` only where phrasing genuinely impairs
understanding. Do not flag mere stylistic preference — the author's plain, direct English
is intentional and should survive the review.

### 2. Structural issues → visible `\todo` notes (appear in the PDF)

For problems the author must actively decide about — undefined notation, a missing
experiment element, a reproducibility gap, a logic jump — insert a todonote so it is
impossible to miss when compiling:

```latex
\todo[inline]{[NOTATION] $\bar{\chi}(u)$ is used here but defined only in Section 3.3.
Define it at first use or add a forward reference.}
```

Tag every note with one of: `[NOTATION]`, `[MISSING]`, `[REPRO]`, `[LOGIC]`.
Prefer `\todo[inline]{...}` over margin notes — the texts are usually too long for the
margin. Inside todo text, escape LaTeX special characters (`%`, `&`, `_`, `#`) and keep
math in `$...$`.

Make sure the preamble loads the package once (add it if absent, after `graphicx`).
Use this compile-safe form — `todonotes.sty` is not installed in every TeX
distribution (the author's minimal TeX Live lacks it), and the annotated file must
compile everywhere:

```latex
% Review notes. Change 'colorinlistoftodos,textsize=small' to 'disable' to hide all notes for submission.
\IfFileExists{todonotes.sty}{%
  \usepackage[colorinlistoftodos,textsize=small]{todonotes}%
}{%
  \newcommand{\todo}[2][]{\par\noindent\fbox{\parbox{\dimexpr\linewidth-2\fboxsep\relax}{\textbf{TODO:} #2}}\par}%
}
```

With the fallback, todos render as plain framed boxes; with the package installed
they become colored notes. Either way the document builds.

### 3. Missing content → fenced draft blocks

When a required element is absent (a definition, a hypothesis, a limitations paragraph),
do not merely point at the hole — write a short candidate text the author can keep, edit,
or delete. Announce it with an inline todo, then fence the draft:

```latex
\todo[inline]{[MISSING] Hypothesis for this experiment was not stated; draft below —
edit, keep, or delete.}
% === SUGGESTED DRAFT (thesis-report-review) ===
We hypothesize that the between-group rejection rate rises with $N$ because ...
% === END SUGGESTED DRAFT ===
```

Drafts must compile, sit at the natural place in the text (a definition goes at first
use, not in an appendix), and be written in the drafting style described below.

## Review passes

Read the **entire document first**, plus the source `.Rmd`/scripts if the user provided
them or they are easy to find next to the report. Then work through five passes. Doing
them in order matters: the inventory feeds every later pass.

### Pass 0 — Inventory (scratch work, not written into the report)

Build three lists for yourself:
- every mathematical symbol and named method (AIC, BIC, LRT, BH adjustment, CvM, ...),
  with the line where it first appears and whether it is defined by then;
- every experiment / diagnostic the report describes;
- every figure and table, and whether the settings that generated it are stated.

### Pass 1 — Grammar

Flag objective errors with `% [GRAMMAR]` comments: agreement, articles, tense, broken or
incomplete sentences, duplicated words, typos in prose and captions. One comment per
issue, placed at the issue.

### Pass 2 — Notation and definitions

Hold the report to this standard: **every symbol and every named tool is defined at or
before first use**, at a level the target reader can follow. A formula plus one plain
sentence is usually enough (see how the report's own AIC/BIC passage does it — that is
the model). For each gap found in the inventory, insert a fenced draft with the
definition at first use, or a `[NOTATION]` todo if the correct definition depends on
something only the author knows (e.g., which exact estimator the code uses — check the
Rmd first before claiming you cannot know).

### Pass 3 — Experiment completeness

For **every** experiment or diagnostic in the report, these ten elements must each be
present, even if only as a single sentence:

1. Settings (parameters, grids, sample sizes, repetitions)
2. Hypothesis (what outcome was expected, and why)
3. Goal (what the experiment is for)
4. Problem statement (the question it answers)
5. Results (what came out)
6. Observations (what is seen in the figures/tables)
7. Discussion (what it means)
8. Advantages and limitations of the method
9. Connection — how it follows from the previous part and leads into the next
10. Why it serves the main goal of the chapter and the thesis

Check each experiment against all ten. When an element is missing:
- if you can infer reasonable content from the report, the Rmd, or the surrounding
  logic → write a fenced draft at the natural place;
- if you cannot → insert a `[MISSING]` todo stating exactly what the author should add
  and what it should cover.

Do not force a rigid template onto the text: an element can live inside a normal
paragraph. The requirement is that the information exists, not that headings exist.

### Pass 4 — Reproducibility

A reader with the report alone should be able to rerun every experiment. Verify the
report states: sample sizes and repetition counts, parameter grids, thresholds and
cutoffs (and why those values), random-seed policy, software (R packages and key
functions, e.g. `copula::exchTest()`), and where data/scripts live (paths or citations).
Flag gaps with `[REPRO]` todos or drafts.

When the source Rmd or scripts are available, **cross-check the numbers**: settings,
thresholds, and reported values in the report must match the analysis. A mismatch
between report and analysis is the most trust-damaging error a deliverable can contain —
flag any with a `[REPRO]` todo quoting both values.

### Pass 5 — End-of-report summary block

Append this comment block at the very end of the `.tex` file (before `\end{document}`
is fine, as comments):

```latex
% ==================== REVIEW SUMMARY (thesis-report-review) ====================
% [ARRANGEMENT] Suggestions for reordering / restructuring for reader flow:
%   1. ...
%   2. ...
% [WRITING LESSONS] The 2-3 most important habits for the next draft:
%   1. ...
%   2. ...
% ===============================================================================
```

- **Arrangement**: concrete reordering suggestions (which section/paragraph to move
  where, and why it improves the reader's path). Suggest only — never reorder yourself.
- **Writing lessons**: two or three *recurring* patterns observed across this document
  (not one-off typos), phrased as forward-looking rules the author can apply when
  writing the next draft from scratch. These serve the author's long-term learning, so
  pick the highest-leverage ones.

## Drafting style for new text

Any text you draft may end up in the final report, so it must not stick out from the
author's own writing. Their style is plain, direct, professional English with short
sentences. Match it:

- clear and concise; no ornate or high-level vocabulary;
- one idea per sentence, logically ordered;
- define before use; prefer a formula plus a plain-language sentence;
- no filler ("it is worth noting that", "importantly").

## Compile safety

The annotated file must still compile. Keep environments balanced, escape special
characters inside todos, keep drafted math simple, and add no packages other than
todonotes. If the report `\input`s tables or figures you cannot see, leave those
mechanisms untouched.

## Final summary to the user

After annotating, tell the user in chat:
- counts per category ([GRAMMAR], [STYLE], [NOTATION], [MISSING], [REPRO], [LOGIC],
  drafts inserted);
- the 3–5 most important findings, in plain language;
- any report-vs-analysis mismatches found (these come first if any exist);
- a reminder: compile once to see the todonotes; switch todonotes to the `disable`
  option (or delete the notes) before sending to the professor.
