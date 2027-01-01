# Total vertex product irregularity strength of regular graphs

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.11760](https://hexagonmath.org/2612.11760).

In 2024 M. Anholcer, A. S. Emadi and D. A. Mojdeh ended a paper on labelings of graphs with a conjecture and two open
problems [1]. The paper in this repository, [paper.tex](paper.tex), answers all three.

## The labeling

A graph is a set of points, some of which are joined by lines. Write a whole number from 1 to s at every point and on
every line. Then multiply, for every point, its own number by the numbers on all lines at this point. The labeling is
allowed if these products are different for all points. The smallest possible s is called the total vertex product
irregularity strength of the graph, or tvps for short.

An example with four points that are all joined to each other: write 2 at the points 3 and 4 and on the lines 1-4, 2-3,
2-4 and 3-4, and write 1 everywhere else.

| Point | Its number | Numbers on its lines | Product |
| --- | --- | --- | --- |
| 1 | 1 | 1, 1, 2 | 2 |
| 2 | 1 | 1, 2, 2 | 4 |
| 3 | 2 | 1, 2, 2 | 8 |
| 4 | 2 | 2, 2, 2 | 16 |

So the numbers 1 and 2 are enough, and this works for any number of points that are all joined to each other. If every
point has only a few lines, larger numbers are needed: with d lines at every point the products have only d + 1 factors,
and n points need n different products.

## The questions and the answers

Look at all graphs with n points and exactly d lines at every point. In [1] it is shown that tvps is at least about
n^(1/(d+1)). The question is how much larger it can be. Below, ln is the natural logarithm and c is a constant.

| Statement for all these graphs | if c may depend on d | with the same c for all d |
| --- | --- | --- |
| tvps is at most c n^(1/(d+1)) ln n (the conjecture) | true | false |
| tvps is at least c n^(1/(d+1)) ln ln n (first problem) | true | false |
| tvps is at least c n^(1/(d+1)) ln n / ln ln n (second problem) | false for every d | false |

In [1] the two problems are printed with n in place of n^(1/(d+1)). Taken literally both have the answer no at once,
because tvps is never larger than n. The paper says why the exponent must be meant.

The paper also shows for which d one constant is enough in the conjecture: for d up to about ln n / ln ln n, and again if
d is at least a fixed power of ln n with an exponent larger than 1, but not in between. For cycles (n points in a ring)
it finds the size of tvps up to a constant factor. It is n^(1/3) (ln n)^b (ln ln n)^(1/2) with b = 0.0900...

## The ideas

- Upper bounds: choose the numbers at random among primes. Two products are equal only if they have the same prime factors,
  which is unlikely. The local lemma of Erdős and Lovász then shows that all products can be different at once. Numbers with
  several prime factors give smaller labels, because there are more of them.
- Lower bounds: there are fewer products than one might think. The multiplication table up to 10 has 100 entries, but
  only 42 different ones. Theorems of Ford [2] and Koukoulopoulos [3] say how many there are for large tables, also with
  more than two factors.
- Cycles: draw a network on the points 1, ..., s in which every line stands for one product. A round trip that uses every
  line exactly once gives a labeling of a cycle, and Euler's theorem says when there is such a round trip.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes a few seconds. The last line has to be CONFIRMED. The
program checks the constants in the proofs for many d and n in exact arithmetic, finds labelings with primes for random
graphs with up to 1000 points, builds the labelings of cycles and of separate lines from the paper, and computes tvps of
small graphs with a complete search.

    python3 second_check.py

This takes a few seconds, too. It shares no code with the first program, computes tvps in another way and counts products
and probabilities by going through all cases. The file
[data.json](data.json) has labelings of four graphs with the smallest possible numbers.

The programs only cover examples. That the theorems hold in general rests on the proofs, which do not use them.

## Earlier work

- Anholcer, Emadi and Mojdeh [1] introduced tvps, proved the first lower bound and the bound n, found upper bounds of the
  size n^(1/3) ln n for cycles, and similar ones for grids on a torus.
- The older version with numbers on the lines only is due to Anholcer [4]. Darda and Hujdurović [5] noticed that it is
  related to multiplication tables.
- That the conjecture is true for fixed d (and for d up to about ln n / ln ln n) also follows in a few lines from a theorem of
  M. Aigner, E. Triesch and Z. Tuza of 1992 [6] on labelings with different collections of labels at all points. The first
  version of the paper did not mention this. The sharper bound for fixed d, the range of d where one constant is not enough,
  the answers to the two problems and the size for cycles do not follow from it.
- How many different numbers a multiplication table has is a question of Erdős. The size was found by Ford [2] for two factors and
  by Koukoulopoulos [3] for more.

How the work was made is stated in the Acknowledgments of the paper.

1. M. Anholcer, A. S. Emadi and D. A. Mojdeh, [Total vertex product irregularity strength of
   graphs](https://doi.org/10.7151/dmgt.2495), *Discussiones Mathematicae Graph Theory* 44 (2024), 1261-1276.
2. K. Ford, [The distribution of integers with a divisor in a given interval](https://arxiv.org/abs/math/0401223),
   *Annals of Mathematics* 168 (2008), 367-433.
3. D. Koukoulopoulos, [Localized factorizations of integers](https://arxiv.org/abs/0809.1072), *Proceedings of the London
   Mathematical Society* 101 (2010), 392-426.
4. M. Anholcer, [Product irregularity strength of graphs](https://doi.org/10.1016/j.disc.2008.10.014), *Discrete
   Mathematics* 309 (2009), 6434-6439.
5. R. Darda and A. Hujdurović, [On bounds for the product irregularity strength of
   graphs](https://doi.org/10.1007/s00373-014-1458-5), *Graphs and Combinatorics* 31 (2015), 1347-1357.
6. M. Aigner, E. Triesch and Z. Tuza, [Irregular assignments and vertex-distinguishing edge-colorings of
   graphs](https://doi.org/10.1016/S0167-5060(08)70896-3), *Annals of Discrete Mathematics* 52 (1992), 1-9.

The paper has the full list of references.

## License and citation

Programs and data: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
