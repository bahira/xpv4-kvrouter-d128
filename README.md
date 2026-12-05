# XPv4 D=128 on the KV-router lifting

**Top-K page routing over a 2^20-key KV cache at D = 128**, with the XPv4 page
bound and an exhaustive oracle.

N = 2^20 keys in pages of 256 (4,096 pages), D = 128. A query must route to the
K pages most likely to hold a high-scoring token, i.e. the K pages with the
largest exact page max `max_t <q,K_t>`. Each page stores the float box `[L,U]`,
the centroid `mu` and the exact radius `R`, and the XPv4 page bound is

```
UB(B) = min( sum_d max(Q_d L_B[d], Q_d U_B[d]),  <Q,mu_B> + |Q| R_B )
```

provably `>=` the exact page max (Hölder + Cauchy-Schwarz). Sorting pages by
decreasing `UB` and stopping once `UB <` the K-th best exact score therefore
returns exactly the brute-force top-K, having fetched far fewer pages.

## Measured on this machine (i7-7660U, 2 cores, WSL Ubuntu, gcc 13.3)

`SIGMA=0.1 K=8 NEEDLES=3`:

```
Build+index: 4432.5 ms (D=128, N=1048576, pages=4096, K=8, needles=3, sigma=0.100)
Brute force top-8: 131.6 ms | pages: 196 931 1024 1187 1605 2048 3072 4030
XPv4 router: 9.2 ms | pages: 196 931 1024 1187 1605 2048 3072 4030 | fetched 67/4096 (1.64%) | same_set=1 | bounds 0 viol
exit 0
```

- **Identical top-K set** to the exhaustive oracle.
- **1.64% of pages fetched** (67 of 4,096), 9.2 ms vs 131.6 ms.
- **0 bound violations** over the 4,096 pages.

## Honest limits

- The bounds are exact FP32 real arithmetic (the XPv4 algebra, not the int8
  quantized production kernel).
- The stop rule is exact given a valid bound; there is no heuristic margin here.
- One synthetic dataset (page-clustered Gaussian keys with 3 planted
  high-score pages). It is not a claim about a real KV cache or scheduler.
- "Fetch" means computing the exact page max in this program; a real router
  would pay DRAM/PCIe traffic per fetched page, which this program does not
  model.

## Build and run

Linux or WSL (POSIX):

```bash
gcc -O3 -march=native xp_kvrouter_d128.c -o xp_kvrouter_d128 -lm
./xp_kvrouter_d128                # SIGMA=0.1 NEEDLES=3
SIGMA=0.05 NEEDLES=6 ./xp_kvrouter_d128
```

or `./run.sh` / `make run`.

## License

MIT.
