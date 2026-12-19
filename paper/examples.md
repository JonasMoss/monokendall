# Candidate applications

Exploratory selection for the manuscript. We inspected several grades, languages,
and lineup subsets. These are descriptive illustrations. The held-out results
check fitting optimism within each candidate, not selection of the examples.

![Three empirical relationships](examples.png)

Dots show observed outcome proportions. Dashed lines separate the two fitted
blocks. Vocabulary counts are binned in groups of 25 for display only.
A line between dots does not imply data at intervening values.

## Suggested text for the main example

How many words does a child say, and has the child begun to combine words?
The two questions measure different aspects of early language. Among 20
Danish forms reporting exactly 35 words, seven indicated word combinations
and thirteen did not. Even the full vocabulary count therefore leaves some
uncertainty about the answer.

In 3,606 Danish Words and Sentences forms from Wordbank, the fitted rule
placed counts below 64 in one group and the remaining counts in another.
Word combinations were reported on 169 of 807 forms in the first group
(21%) and 2,642 of 2,799 in the second (94%). Knowing the vocabulary count
saved 50% of the pairwise loss in ordering combination status. Knowing
combination status saved 32% in ordering vocabulary counts. Kendall's
tau-b was 0.54 in both directions.

The split describes this sample of forms from ages 16 to 36 months. Both
measures come from the same caregiver inventory and vary with age. The split
is neither a developmental milestone nor a recommendation for screening.
Source: [Wordbank book, Chapter 13](https://langcog.github.io/wordbank-book/grammar.html),
[archived analysis data](https://github.com/langcog/wordbank-book/tree/859392a25660f7253c5f4b9ec1f1efc3eb4409b7/data/grammar).
Use the authors' binary coding of the combining item and raw production count.

## Education alternative

Among 649 Portuguese-language students, 72 had a second-period grade of 9.
Of these, 49 finished with at least 10 out of 20 and 23 did not.
The best split separated second-period grades below 9 from those of 9 or
higher. It saved 54% of loss predicting final status, versus 26% going
backwards. We defined status from the final grade, not the earlier grade.
Grades from the same course may share assessment inputs.
Source: [Cortez, Student Performance](https://archive.ics.uci.edu/dataset/320/student-performance).
The math and Portuguese files overlap and should not be pooled.

## A counterexample worth discussing

In the [Ayala, Smith and Wells experiment](https://doi.org/10.1037/xap0000527),
use all 2,773 simultaneous lineup decisions in the
[OSF full data](https://osf.io/x2ru4/), including filler choices. Count hits
and correct rejections as correct. At confidence 0, 13/39 decisions were
correct, compared with 342/390 at confidence 100. Yet all 1,023 nonconstant
monotone partitions of the 11 ratings have negative gain. For every pair
separated by the rule a correct strict ordering earns one point, but a
reversal or a false distinction between two equally accurate decisions
loses one. No partition wins on more than half its separated pairs.
Thus zero means no gain under this loss, even with a clear probability
trend. This is an illustration of the score, not a replication of the
authors' original analyses or a statement about legal evidence.

## Reproduction

From paper/ run python examples.py with openpyxl and pyarrow, then
Rscript examples.R with monokendall installed. The downloader checks SHA-256
and keeps the source files in ignored build/data/. The results in examples.csv
use forward for the graded predictor to binary outcome, and reverse for the
opposite direction. The blocks column gives the first observed predictor
value in each fitted block. For school data, each school is predicted by the
other. For Wordbank and OSF, use five fixed-seed folds of forms and decisions,
respectively. The splits are shared across directions. Pool test losses and
baseline losses within folds, never comparing observations across folds.
Cuts for unseen values are halfway between the nearest training blocks.
