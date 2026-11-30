# Cut-off sensitivity of the Section 6 classification (post hoc), unrounded inputs

Settings: harm cut-off in {-0.05, -0.10, -0.15} x visibility cut-off in {0.2, 0.4, 0.6} x threshold in {pooled, within-donor} = 18. 'n same' = settings that give the modal quadrant; 'stable' = 18/18, else 'boundary'. Delta and power are not rounded before classification (the table prints 4 decimals; the CSV files keep full precision).

| cell | T | delta | power pooled | power donor | modal quadrant | n same /18 | status |
|---|---|---|---|---|---|---|---|
| delay:0.1 | 10 | -0.0060 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| delay:0.1 | 30 | +0.0033 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| delay:0.2 | 10 | -0.0404 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| delay:0.2 | 30 | -0.0174 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| delay:0.3 | 10 | -0.0826 | 0.00 | 0.00 | not harmful & invisible | 12 | boundary |
| delay:0.3 | 30 | -0.0561 | 0.00 | 0.00 | not harmful & invisible | 12 | boundary |
| delay:0.5 | 10 | -0.1775 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| delay:0.5 | 30 | -0.1506 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| lever:0.5 | 10 | +0.0017 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| lever:0.5 | 30 | -0.0037 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| lever:1 | 10 | -0.0053 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| lever:1 | 30 | -0.0019 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| lever:2 | 10 | -0.0278 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| lever:2 | 30 | +0.0017 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| lever:4 | 10 | -0.1680 | 0.01 | 0.45 | harmful & invisible | 12 | boundary |
| lever:4 | 30 | -0.0031 | 0.01 | 0.45 | not harmful & invisible | 12 | boundary |
| lever:8 | 10 | -0.6162 | 0.43 | 0.70 | harmful & visible | 15 | boundary |
| lever:8 | 30 | -0.0134 | 0.43 | 0.70 | not harmful & visible | 15 | boundary |
| lever:16 | 10 | -0.8719 | 0.54 | 0.90 | harmful & visible | 15 | boundary |
| lever:16 | 30 | -0.0433 | 0.54 | 0.90 | not harmful & visible | 15 | boundary |
| offset:0.5 | 10 | -0.0156 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| offset:0.5 | 30 | -0.0014 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| offset:1 | 10 | -0.0313 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| offset:1 | 30 | -0.0009 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| offset:2 | 10 | -0.0867 | 0.00 | 0.00 | not harmful & invisible | 12 | boundary |
| offset:2 | 30 | -0.0026 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| offset:4 | 10 | -0.2685 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| offset:4 | 30 | -0.0042 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| offset:8 | 10 | -0.7195 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| offset:8 | 30 | -0.0096 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| offset:16 | 10 | -0.8819 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| offset:16 | 30 | -0.0339 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| colorR:5 | 10 | -0.0305 | 0.35 | 0.56 | not harmful & visible | 9 | boundary |
| colorR:5 | 30 | -0.0049 | 0.35 | 0.56 | not harmful & visible | 9 | boundary |
| colorR:15 | 10 | -0.0460 | 0.31 | 0.38 | not harmful & invisible | 12 | boundary |
| colorR:15 | 30 | -0.0072 | 0.31 | 0.38 | not harmful & invisible | 12 | boundary |
| colorR:45 | 10 | -0.0783 | 0.13 | 0.34 | not harmful & invisible | 10 | boundary |
| colorR:45 | 30 | -0.0090 | 0.13 | 0.34 | not harmful & invisible | 15 | boundary |
| colorR:120 | 10 | -0.0929 | 0.12 | 0.45 | not harmful & invisible | 8 | boundary |
| colorR:120 | 30 | -0.0112 | 0.12 | 0.45 | not harmful & invisible | 12 | boundary |
| qscale:0.1 | 10 | -0.7988 | 0.07 | 0.16 | harmful & invisible | 18 | stable |
| qscale:0.1 | 30 | -0.8808 | 0.07 | 0.16 | harmful & invisible | 18 | stable |
| qscale:0.3 | 10 | -0.5175 | 0.00 | 0.01 | harmful & invisible | 18 | stable |
| qscale:0.3 | 30 | -0.6573 | 0.00 | 0.01 | harmful & invisible | 18 | stable |
| qscale:3 | 10 | +0.0957 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| qscale:3 | 30 | +0.0681 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| qscale:10 | 10 | +0.1097 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| qscale:10 | 30 | +0.0763 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| rscale:0.5 | 10 | +0.0718 | 0.44 | 0.99 | not harmful & visible | 15 | boundary |
| rscale:0.5 | 30 | +0.0318 | 0.44 | 0.99 | not harmful & visible | 15 | boundary |
| rscale:1.5 | 10 | -0.1236 | 0.95 | 1.00 | harmful & visible | 12 | boundary |
| rscale:1.5 | 30 | -0.0646 | 0.95 | 1.00 | not harmful & visible | 12 | boundary |
| rscale:2.5 | 10 | -0.4230 | 1.00 | 1.00 | harmful & visible | 18 | stable |
| rscale:2.5 | 30 | -0.2161 | 1.00 | 1.00 | harmful & visible | 18 | stable |
| rscale:4 | 10 | -0.6456 | 1.00 | 1.00 | harmful & visible | 18 | stable |
| rscale:4 | 30 | -0.4420 | 1.00 | 1.00 | harmful & visible | 18 | stable |
| biasdrift:1 | 10 | -0.0138 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| biasdrift:1 | 30 | -0.0385 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| biasdrift:3 | 10 | -0.0999 | 0.00 | 0.00 | not harmful & invisible | 12 | boundary |
| biasdrift:3 | 30 | -0.2448 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| biasdrift:6 | 10 | -0.3392 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| biasdrift:6 | 30 | -0.6184 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| biasdrift:16 | 10 | -0.7667 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| biasdrift:16 | 30 | -0.8747 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| gap:0.5 | 10 | -0.0314 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| gap:0.5 | 30 | -0.0199 | 0.00 | 0.00 | not harmful & invisible | 18 | stable |
| gap:1 | 10 | -0.0572 | 0.00 | 0.00 | not harmful & invisible | 12 | boundary |
| gap:1 | 30 | -0.0793 | 0.00 | 0.00 | not harmful & invisible | 12 | boundary |
| gap:2 | 10 | -0.1554 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| gap:2 | 30 | -0.2462 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| gap:4 | 10 | -0.3060 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| gap:4 | 30 | -0.4234 | 0.00 | 0.00 | harmful & invisible | 18 | stable |
| transpose:1 | 10 | -0.0758 | 0.02 | 0.07 | not harmful & invisible | 12 | boundary |
| transpose:1 | 30 | -0.1021 | 0.02 | 0.07 | harmful & invisible | 12 | boundary |
| yaw90:1 | 10 | -0.1245 | 0.00 | 0.00 | harmful & invisible | 12 | boundary |
| yaw90:1 | 30 | -0.1465 | 0.00 | 0.00 | harmful & invisible | 12 | boundary |

Counts: T=10 stable 23, boundary 15; T=30 stable 25, boundary 13.
