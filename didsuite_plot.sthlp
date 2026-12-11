{smcl}
{* *! didsuite_plot 0.2.0, 11dec2026}{...}
{title:Title}
{p 4 4 2}{cmd:didsuite_plot} — Plot standardized DiD event results

{title:Syntax}
{p 4 8 2}{cmd:didsuite_plot} [{cmd:, name(graphname) saving(filename)
export(filename) replace}]

{title:Description}
{p 4 4 2}Run after {help didsuite_event}. The plot consumes
{cmd:e(event_study)}, preserves your data and estimation results, and labels the
confidence interval type and level. It annotates the contributing treated-cluster
count at each horizon. Reference periods are labelled {it:ref.}; unavailable
intervals are omitted and unavailable effects leave gaps. Intervals are pointwise.

{p 4 4 2}{cmd:saving()} saves Stata's graph format. {cmd:export()} uses
{cmd:graph export} and accepts its extension-selected formats, such as PDF or PNG.
Existing output files require {cmd:replace}.
