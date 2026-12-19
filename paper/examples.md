# Candidate applications

Exploratory selection for the manuscript. We inspected several grades, languages,
and lineup subsets. These are descriptive illustrations. The held-out results
check fitting optimism within each candidate, not selection of the examples.

![Three empirical relationships](examples.png)

Dots show observed outcome proportions. Vocabulary counts are binned in groups of 25 for display only.
A line between dots does not imply data at intervening values.

## Suggested text for the main example

How many words does a child say, and has the child begun to combine words?
The two questions measure different aspects of early language. Among 20
Danish forms reporting exactly 35 words, seven indicated word combinations
and thirteen did not. Even the full vocabulary count therefore leaves some
uncertainty about the answer.

Among 3,606 Danish Words and Sentences forms from Wordbank, consider
a pair where only one child combines words. The fitted vocabulary ranking
identifies which child combines words with 96.1% accuracy, counting tied
predictions as half correct. In the reverse direction, among pairs with
different vocabulary sizes, combination status identifies the child with
the larger vocabulary with 65.9% accuracy. The corresponding scores are
0.923 and 0.317. Kendall's tau-b is 0.54 in both directions.

These are in-sample results. Five-fold held-out scores were 0.918 and
0.317. Both measures come from the same caregiver inventory and vary
with age. The forms cover ages 16 to 36 months.
Source: [Wordbank book, Chapter 13](https://langcog.github.io/wordbank-book/grammar.html),
[archived analysis data](https://github.com/langcog/wordbank-book/tree/859392a25660f7253c5f4b9ec1f1efc3eb4409b7/data/grammar).
Use the authors' binary coding of the combining item and raw production count.

## Education alternative

Among 649 Portuguese-language students, 72 had a second-period grade of 9.
Of these, 49 finished with at least 10 out of 20 and 23 did not.
The score was 0.923 for predicting final pass status from second-period
grades and 0.269 in reverse. Pass status was defined from the final grade.
Grades from the same course may share assessment inputs.
Source: [Cortez, Student Performance](https://archive.ics.uci.edu/dataset/320/student-performance).
The math and Portuguese files overlap and should not be pooled.

## Confidence and accuracy

In the [Ayala, Smith and Wells experiment](https://doi.org/10.1037/xap0000527),
use all 2,773 simultaneous lineup decisions in the
[OSF full data](https://osf.io/x2ru4/), including filler choices. Count hits
and correct rejections as correct. At confidence 0, 13/39 decisions were
correct, compared with 342/390 at confidence 100. The optimal ranking pools confidence
30 and 40. Its AUC is 0.7115, giving a score of 0.4231. In reverse the
score is 0.2236. The held-out scores are 0.4211 and 0.2244. The original
loss charged for separating equally accurate decisions and yielded zero
in the forward direction. See [the penalty analysis](lambda.md).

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
