# Kalai's face bound from local linear dependencies

In 1989 Gil Kalai conjectured that a centrally symmetric convex polytope of dimension d has at least 3^d nonempty faces, counting the polytope itself. This paper proves it for polytopes with few more vertices than necessary, if their small faces are simplices.

> **Theorem.** Let P be a centrally symmetric polytope of dimension d with d + r antipodal pairs of vertices. If every proper face of dimension less than 1500r − 1 is a simplex, then P has at least **3^d** nonempty faces. Equality holds only for linear images of the cross-polytope.

Nothing is assumed about the larger faces. For a fixed r the condition concerns faces of bounded dimension, however large d is. A local version has no limit on the number of vertices: it replaces r by the dimension of a space of linear dependencies near each face. The dual statements hold as well. The number 1500 comes from a short estimate and is not the best possible.

The proof compares the ordinary face count with the toric h-vector. Each nonsimplex face makes the two differ. The paper builds enough classes on which central symmetry acts by −1 to pay for that difference, with random sign changes to keep them independent.

- The paper: [PDF](paper/main.pdf), [source](paper/main.tex), [Hexagon 2612.10359](https://hexagonmath.org/2612.10359), [interactive page](https://onlytheorems.com/paper/local-dependencies)
- Tests: [bounds.py](check/bounds.py), [classes.py](check/classes.py)

## Check it yourself

The proof is ordinary mathematics. It uses published results on combinatorial intersection cohomology by A'Campo-Neuen, Braden and Karu, and it has no Lean version. The programs need only Python 3.

```sh
python3 check/bounds.py      # the numerical inequalities, exact, at once
python3 check/classes.py     # the counts behind the proof on 224 polytopes, about 30 seconds
```

Both ran on this version, with the output in the `.txt` files next to them. The examples in `classes.py` are much smaller than the ones in the theorem, so they test the method and not the theorem itself.

## Who did what

The mathematics was found and written by AI systems run by Mack Grenfell. GPT-6.3 Astra, working in Codex, found the theorems and proofs and wrote the text. Claude Opus 5.6 read the proof again line by line, wrote the second program and edited the paper.

No person has checked the proofs, and the paper has not been peer reviewed. If you find a mistake, please open an issue.

Code is under the MIT licence, and the paper is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
