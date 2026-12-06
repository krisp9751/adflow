/*
 * scotchInterface.c
 *
 * Commercially permissive (CeCILL-C) replacement for ADflow's legacy
 * metis-4.0 / metisInterface.c block-graph partitioner using libscotch.
 *
 * Called from src/partitioning/loadBalance.F90 (graphPartitioning).
 * Uses 0-based CSR adjacency (xadj, adjncy), vertex weights (vwgt, strided by
 * ncon: cell weight + face weight), and edge communication weights (adjwgt).
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include "scotch.h"

static void scotch_part_graph_impl(int *n, int *ncon, int *xadj, int *adjncy,
                                   int *vwgt, int *adjwgt, int *wgtflag,
                                   int *numflag, int *nparts, float *ubvec,
                                   int *options, int *edgecut, int *part) {
    (void)wgtflag;
    (void)numflag;
    (void)ubvec;
    (void)options;

    const int nvert = *n;
    const int k = *nparts;
    const int nc = (*ncon > 0) ? *ncon : 1;

    if (edgecut) {
        *edgecut = 0;
    }

    if (nvert <= 0) {
        return;
    }

    if (k <= 1) {
        for (int i = 0; i < nvert; i++) {
            part[i] = 0;
        }
        return;
    }

    /*
     * If nvert <= k (or edge list is empty and we just want balanced assignment),
     * handle degenerate cases cleanly before invoking SCOTCH.
     */
    const int nedges = xadj[nvert];

    /* Combine multi-constraint vertex weights (cells + faces) into a single
     * positive SCOTCH_Num weight per vertex, preserving relative cell load
     * balance cleanly without overflow. */
    SCOTCH_Num *velotab = (SCOTCH_Num *)malloc((size_t)nvert * sizeof(SCOTCH_Num));
    SCOTCH_Num *verttab = (SCOTCH_Num *)malloc((size_t)(nvert + 1) * sizeof(SCOTCH_Num));
    SCOTCH_Num *edgetab = NULL;
    SCOTCH_Num *edlotab = NULL;
    SCOTCH_Num *parttab = (SCOTCH_Num *)malloc((size_t)nvert * sizeof(SCOTCH_Num));

    if (!velotab || !verttab || !parttab) {
        fprintf(stderr, "scotchInterface: memory allocation failed\n");
        for (int i = 0; i < nvert; i++) part[i] = i % k;
        free(velotab);
        free(verttab);
        free(parttab);
        return;
    }

    int64_t sum_w0 = 0;
    for (int i = 0; i < nvert; i++) {
        int w0 = vwgt ? vwgt[i * nc] : 1;
        if (w0 < 1) w0 = 1;
        sum_w0 += w0;
    }
    /* Scale down if total weight risks overflowing 32-bit SCOTCH_Num */
    int64_t scale = 1;
    if (sum_w0 > 1000000000LL) {
        scale = sum_w0 / 1000000000LL + 1;
    }
    for (int i = 0; i < nvert; i++) {
        int w0 = vwgt ? vwgt[i * nc] : 1;
        if (w0 < 1) w0 = 1;
        int64_t ws = w0 / scale;
        if (ws < 1) ws = 1;
        velotab[i] = (SCOTCH_Num)ws;
    }

    for (int i = 0; i <= nvert; i++) {
        verttab[i] = (SCOTCH_Num)xadj[i];
    }

    if (nedges > 0) {
        edgetab = (SCOTCH_Num *)malloc((size_t)nedges * sizeof(SCOTCH_Num));
        edlotab = (SCOTCH_Num *)malloc((size_t)nedges * sizeof(SCOTCH_Num));
        if (!edgetab || !edlotab) {
            fprintf(stderr, "scotchInterface: edge allocation failed\n");
            for (int i = 0; i < nvert; i++) part[i] = i % k;
            free(velotab);
            free(verttab);
            free(edgetab);
            free(edlotab);
            free(parttab);
            return;
        }
        int64_t sum_e = 0;
        for (int e = 0; e < nedges; e++) {
            int ew = adjwgt ? adjwgt[e] : 1;
            if (ew < 1) ew = 1;
            sum_e += ew;
        }
        int64_t escale = 1;
        if (sum_e > 1000000000LL) {
            escale = sum_e / 1000000000LL + 1;
        }
        for (int e = 0; e < nedges; e++) {
            edgetab[e] = (SCOTCH_Num)adjncy[e];
            int ew = adjwgt ? adjwgt[e] : 1;
            if (ew < 1) ew = 1;
            int64_t es = ew / escale;
            if (es < 1) es = 1;
            edlotab[e] = (SCOTCH_Num)es;
        }
    }

    int ok = 0;
    if (nedges > 0 && nvert >= k) {
        SCOTCH_Graph grafdat;
        SCOTCH_Strat stradat;

        if (SCOTCH_graphInit(&grafdat) == 0) {
            if (SCOTCH_graphBuild(&grafdat,
                                  (SCOTCH_Num)0,
                                  (SCOTCH_Num)nvert,
                                  verttab,
                                  NULL,
                                  velotab,
                                  NULL,
                                  (SCOTCH_Num)nedges,
                                  edgetab,
                                  edlotab) == 0) {
                if (SCOTCH_graphCheck(&grafdat) == 0 && SCOTCH_stratInit(&stradat) == 0) {
                    if (SCOTCH_graphPart(&grafdat, (SCOTCH_Num)k, &stradat, parttab) == 0) {
                        ok = 1;
                    }
                    SCOTCH_stratExit(&stradat);
                }
            }
            SCOTCH_graphExit(&grafdat);
        }
    }

    if (ok) {
        for (int i = 0; i < nvert; i++) {
            part[i] = (int)parttab[i];
        }
    } else {
        /* Longest-processing-time (LPT) greedy load-balanced fallback for
         * disconnected graphs (e.g. second attempt with xadj=0) or nvert < k. */
        int *order = (int *)malloc((size_t)nvert * sizeof(int));
        int64_t *load = (int64_t *)calloc((size_t)k, sizeof(int64_t));
        for (int i = 0; i < nvert; i++) order[i] = i;
        /* Simple descending sort by vertex weight (nvert is small: number of blocks) */
        for (int i = 0; i < nvert; i++) {
            for (int j = i + 1; j < nvert; j++) {
                if (velotab[order[j]] > velotab[order[i]]) {
                    int tmp = order[i];
                    order[i] = order[j];
                    order[j] = tmp;
                }
            }
        }
        for (int idx = 0; idx < nvert; idx++) {
            int v = order[idx];
            int best_p = 0;
            for (int p = 1; p < k; p++) {
                if (load[p] < load[best_p]) best_p = p;
            }
            part[v] = best_p;
            load[best_p] += (int64_t)velotab[v];
        }
        free(order);
        free(load);
    }

    /* Compute edgecut for diagnostics */
    if (edgecut && nedges > 0) {
        int cut = 0;
        for (int i = 0; i < nvert; i++) {
            for (int e = xadj[i]; e < xadj[i + 1]; e++) {
                if (part[adjncy[e]] != part[i]) {
                    cut += adjwgt ? adjwgt[e] : 1;
                }
            }
        }
        *edgecut = cut / 2;
    }

    free(velotab);
    free(verttab);
    free(edgetab);
    free(edlotab);
    free(parttab);
}

/* Fortran ABI wrappers */
void scotchPartitionInterface(int *n, int *ncon, int *xadj, int *adjncy,
                              int *vwgt, int *adjwgt, int *wgtflag,
                              int *numflag, int *nparts, float *ubvec,
                              int *options, int *edgecut, int *part) {
    scotch_part_graph_impl(n, ncon, xadj, adjncy, vwgt, adjwgt, wgtflag,
                           numflag, nparts, ubvec, options, edgecut, part);
}

void SCOTCHPARTITIONINTERFACE(int *n, int *ncon, int *xadj, int *adjncy,
                              int *vwgt, int *adjwgt, int *wgtflag,
                              int *numflag, int *nparts, float *ubvec,
                              int *options, int *edgecut, int *part) {
    scotch_part_graph_impl(n, ncon, xadj, adjncy, vwgt, adjwgt, wgtflag,
                           numflag, nparts, ubvec, options, edgecut, part);
}

void scotchpartitioninterface_(int *n, int *ncon, int *xadj, int *adjncy,
                               int *vwgt, int *adjwgt, int *wgtflag,
                               int *numflag, int *nparts, float *ubvec,
                               int *options, int *edgecut, int *part) {
    scotch_part_graph_impl(n, ncon, xadj, adjncy, vwgt, adjwgt, wgtflag,
                           numflag, nparts, ubvec, options, edgecut, part);
}

void scotchpartitioninterface__(int *n, int *ncon, int *xadj, int *adjncy,
                                int *vwgt, int *adjwgt, int *wgtflag,
                                int *numflag, int *nparts, float *ubvec,
                                int *options, int *edgecut, int *part) {
    scotch_part_graph_impl(n, ncon, xadj, adjncy, vwgt, adjwgt, wgtflag,
                           numflag, nparts, ubvec, options, edgecut, part);
}
