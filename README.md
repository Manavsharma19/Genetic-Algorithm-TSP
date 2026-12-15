# Genetic Algorithm for the Travelling Salesman Problem

Manav Sharma

A genetic algorithm (GA) that solves the Travelling Salesman Problem: visit every city exactly once, return home, and keep the total distance as short as possible. I implemented two extra genetic operators, **uniform crossover** and **inversion mutation**. I then ran a set of experiments to measure how each GA setting affects tour quality and runtime, on a 100-city and a 300-city instance.

## Repository contents

| Path | Description |
| --- | --- |
| `ga_tsp.py` | The GA: selection, crossover, mutation, elitism, the main loop and the command-line interface. |
| `tsp_individual.py` | A single tour (chromosome) and its fitness, the total tour length. |
| `data/inst-e.tsp` | A 100-city instance. |
| `data/inst-f.tsp` | A 300-city instance. |
| `results/` | Convergence plots for the best configuration. |
| `requirements.txt` | The Python packages needed to run the code. |

## How the GA works

Each chromosome is a tour: an ordering of the cities. Its fitness is the total tour length, so lower is better. Distances are Euclidean, rounded to whole numbers.

1. **Initialisation:** a population of random tours.
2. **Selection:** truncation selection puts the best `trunk` fraction of the population into a mating pool. Parents are then picked from the pool at random.
3. **Crossover** (applied with probability `Pc`; otherwise a parent is copied unchanged):
   - **Order crossover (OX):** copies the first part of parent A, up to a random cut point, then fills in the remaining cities in the order they appear in parent B.
   - **Uniform crossover (added by me):** a random binary mask decides, position by position, which positions take parent A's city. The empty positions are then filled with the unused cities in parent B's order, so the child is always a valid tour.
4. **Mutation** (applied with probability `Pm` per chromosome):
   - **Reciprocal exchange:** swaps two random cities.
   - **Inversion (added by me):** reverses the section of the tour between two random positions.
5. **Elitism:** the best `elites` fraction of the population passes unchanged into the next generation.
6. **Repeat** for a set number of generations, keeping track of the best tour found so far.

I also added per-generation tracking of the best tour and the metrics reported over multiple runs: the best tour, the average best tour, the average best initial tour and the total runtime. Each run uses its own fixed seed, so results are reproducible.

## Running it

```bash
pip install -r requirements.txt
python ga_tsp.py inst_file nRuns nIters popSize xoverH Pc mutH Pm elites trunk
```

| Argument | Meaning | Default |
| --- | --- | --- |
| `inst_file` | Path to the instance file. | |
| `nRuns` | Number of independent runs. | 10 |
| `nIters` | Generations per run. | 1000 |
| `popSize` | Population size. | 100 |
| `xoverH` | Crossover operator: 0 = order (OX), 1 = uniform. | 0 |
| `Pc` | Crossover probability. | 0.9 |
| `mutH` | Mutation operator: 0 = reciprocal exchange, 1 = inversion. | 0 |
| `Pm` | Mutation probability per chromosome. | 0.2 |
| `elites` | Fraction of the population kept as elites. | 0.1 |
| `trunk` | Fraction of the population used for truncation selection. | 0.5 |

To run the best configuration found (OX crossover with inversion mutation):

```bash
python ga_tsp.py data/inst-e.tsp 10 1000 100 0 0.9 1 0.2 0.1 0.5
```

The script prints the best tour length, the average best and average best initial tour lengths across runs, the total runtime, and the best tour.

## Results

Each table below compares settings that differ in one parameter only. The instance coordinates are large, so tour lengths run into the millions. "Best" is the shortest tour found across all runs, and "Average" is the mean of each run's best tour.

### Overall

The best configuration was **order crossover with inversion mutation** (Pc 0.9, Pm 0.2, elitism 0.1, population 100, 1,000 generations):

| Instance | Average best initial tour | Best tour found | Average best tour | Reduction |
| --- | --- | --- | --- | --- |
| inst-e (100 cities) | 10,928,272 | **2,489,680** | 2,632,695 | 75.9% |
| inst-f (300 cities) | 104,661,119 | **12,576,613** | 13,908,065 | 86.7% |

| inst-e | inst-f |
| --- | --- |
| ![Convergence on inst-e](results/convergence_inst-e.png) | ![Convergence on inst-f](results/convergence_inst-f.png) |

On the 100-city instance, the GA improves quickly and levels off after about 600 generations. On the 300-city instance, the curve is still falling at generation 1,000, so more generations would probably find shorter tours.

### Crossover operator

Settings: inversion mutation, Pc 0.9, Pm 0.2, elitism 0.1, 20 runs.

| Crossover | inst-e best | inst-e average | inst-e time | inst-f best | inst-f average | inst-f time |
| --- | --- | --- | --- | --- | --- | --- |
| **Order (OX)** | **2,489,680** | **2,632,996** | 507 s | **12,576,613** | **14,019,836** | 2,607 s |
| Uniform | 3,028,875 | 3,344,980 | 541 s | 30,648,537 | 33,618,517 | 1,551 s |

OX wins clearly, and the gap grows with problem size: on inst-f, OX's tours are less than half as long. The reason is that a tour's length depends on which cities are **next to each other**, not on their absolute positions. OX copies a whole unbroken stretch of parent A, which keeps those neighbour pairs intact. Uniform crossover picks positions independently, which breaks most of the good neighbour pairs. On inst-f, OX took longer to run, because building the child checks list membership repeatedly.

### Mutation operator

Settings: Pc 0.9, Pm 0.2, elitism 0.1, 10 runs.

| Crossover + mutation | inst-e best | inst-e average | inst-f best | inst-f average |
| --- | --- | --- | --- | --- |
| OX + **inversion** | **2,489,680** | **2,632,695** | **12,576,613** | **13,908,065** |
| OX + reciprocal exchange | 3,538,551 | 3,766,410 | not run | not run |
| Uniform + **inversion** | 3,099,417 | 3,352,165 | 30,648,537 | 33,919,806 |
| Uniform + reciprocal exchange | 3,710,385 | 3,930,168 | 37,035,142 | 41,428,309 |

Inversion beat reciprocal exchange with both crossovers. Reversing a section of the tour changes only the two edges at its ends (it's the classic 2-opt move), so it can untangle a crossing in the route without disturbing anything else. Swapping two cities changes up to four edges at once, which is more disruptive.

### Crossover probability

Settings: uniform crossover, reciprocal exchange, Pm 0.2, elitism 0.1, 10 runs.

| Pc | inst-e best | inst-e average | inst-f best | inst-f average |
| --- | --- | --- | --- | --- |
| 0.7 | 3,760,704 | 4,107,145 | 36,050,805 | 39,717,436 |
| 0.9 | 3,710,385 | 3,930,168 | 37,035,142 | 41,428,309 |
| **1.0** | **2,960,624** | **3,361,424** | **20,224,728** | **35,445,319** |

Crossing over every time (Pc 1.0) gave the best results on both instances. When Pc is lower, more children are plain copies of a parent, which slows down the mixing of good partial tours.

### Mutation probability

Settings: uniform crossover, reciprocal exchange, Pc 1.0, elitism 0.1, 10 runs.

| Pm | inst-e best | inst-e average | inst-f best | inst-f average |
| --- | --- | --- | --- | --- |
| 0.1 | 3,224,316 | 3,735,246 | 23,782,214 | 35,705,677 |
| **0.2** | **2,960,624** | **3,361,424** | **20,224,728** | **35,445,319** |
| 0.4 | 3,242,407 | 3,598,682 | 27,001,375 | 40,231,436 |

The default of 0.2 worked best. At 0.1 there is too little exploration, and at 0.4 mutation breaks up good tours faster than selection can preserve them.

### Elitism

Settings: uniform crossover, reciprocal exchange, Pc 1.0, Pm 0.4, 10 runs.

| Elitism | inst-e best | inst-e average | inst-f best | inst-f average |
| --- | --- | --- | --- | --- |
| 0.1 | 3,242,407 | **3,598,682** | 27,001,375 | 40,231,436 |
| 0.0 | **3,118,156** | 4,332,914 | **24,978,626** | **28,096,028** |

The results are mixed. Without elitism, inst-e's average got clearly worse, because good tours could be lost between generations. On inst-f, both the average and the best improved, probably because the extra diversity helped on the larger instance. (Pm was 0.4 in this comparison, so the population was already being disrupted heavily.)

### Population size vs generations

Settings: uniform crossover, reciprocal exchange, Pm 0.4, no elitism, 10 runs. Each configuration produces the same total number of tours (100,000).

| Population × generations | inst-e best | inst-e average | inst-e time | inst-f best | inst-f average | inst-f time |
| --- | --- | --- | --- | --- | --- | --- |
| 50 × 2,000 | **2,760,653** | **4,044,080** | 195 s | 27,379,202 | 34,571,174 | 550 s |
| 100 × 1,000 | 3,118,156 | 4,332,914 | 180 s | **24,978,626** | **28,096,028** | 493 s |
| 200 × 500 * | 4,795,730 | 5,127,407 | 161 s | 25,621,755 | 34,430,909 | 463 s |

\* This run used Pc 0.7 instead of 1.0, so it isn't a perfectly controlled comparison.

For the same total number of tours, the small instance did best with a small population and more generations: a longer search. The larger instance did best with the balanced 100 × 1,000. A large population with few generations ran out of generations before it could converge.

### Number of runs

Settings: OX crossover, inversion mutation, the other parameters at their defaults.

| Runs | inst-e best | inst-e average | inst-f best | inst-f average |
| --- | --- | --- | --- | --- |
| 10 | 2,489,680 | 2,632,695 | 12,576,613 | 13,908,065 |
| 20 | 2,489,680 | 2,632,996 | 12,576,613 | 14,019,836 |
| 30 | 2,489,680 | 2,627,716 | 12,576,613 | 14,102,951 |

More runs don't change the algorithm's behaviour. The best tours stayed the same, and the averages stayed within about 1%, which shows that 10 runs already give a reliable estimate.

## Conclusions

- **Operators matter most.** Order crossover with inversion mutation was by far the best combination, because both operators preserve which cities sit next to each other in a tour.
- **Probabilities matter less.** Pc 1.0 and Pm 0.2 worked best, but they made a smaller difference than the choice of operators.
- **Elitism and population shape depend on the instance.** Elitism helped the small instance's consistency, while extra diversity helped the large one.
- **The large instance needs more search.** The 300-city run was still improving at 1,000 generations.

## Acknowledgements

The GA framework (`BasicTSP`, OX crossover, reciprocal exchange mutation, truncation selection and elitism) and `tsp_individual.py` are based on a GA template for the TSP by D. Grimes. I implemented uniform crossover, inversion mutation, the per-generation tracking, the run metrics and the command-line interface, and designed and ran the experiments.
