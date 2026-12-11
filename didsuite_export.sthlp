{smcl}
{* *! didsuite_export 0.2.0, 11dec2026}{...}
{title:Title}
{p 4 4 2}{cmd:didsuite_export} — Publication tables from DiD Suite results

{title:Syntax}
{p 4 8 2}{cmd:didsuite_export using} {it:filename},
{cmd:format(latex|markdown)} [{cmd:replace}]

{title:Description}
{p 4 4 2}Run after {help didsuite}. Single- and multiple-specification results
use the same exporter. Each model is a separate readable block with its name,
estimator variant, target, ATT, status, input observation and cluster counts,
followed by native, jackknife, coefficient-RI, and native-studentized-RI rows.
Native and jackknife rows include standard errors, confidence limits, p-values,
and the stored reference distribution. Missing quantities are written as N/A.

{p 4 4 2}The command reads {cmd:e(results)}, including the named columns
{cmd:native_ci_lower}, {cmd:native_ci_upper}, {cmd:jackknife_ci_lower}, and
{cmd:jackknife_ci_upper}. It does not recalculate intervals or relabel native
inference. Model metadata comes from {cmd:e(model1)}, {cmd:e(variant1)},
{cmd:e(target1)}, and {cmd:e(status1)}, and corresponding macros for later rows.
Missing metadata is labelled as not recorded. The confidence level comes from
{cmd:e(level)}; if absent, intervals are labelled as stored.

{p 4 4 2}The LaTeX fragment requires {cmd:\usepackage{booktabs}}. It uses
six-column inference panels instead of one very wide table. Targets wrap in a
paragraph box. Markdown uses the same panels. LaTeX special characters and
Markdown delimiters in model and target text are escaped, not interpreted as
formatting or commands. Existing output files require {cmd:replace}.

{title:Examples}
{p 4 4 2}{cmd:didsuite_export using comparison.tex, format(latex) replace}
{p 4 4 2}{cmd:didsuite_export using comparison.md, format(markdown) replace}
