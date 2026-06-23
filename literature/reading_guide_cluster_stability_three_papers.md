# Reading Guide: Three Papers on Resampling-Based Cluster Stability

Prepared from the three local PDFs:

- Monti et al., *Consensus Clustering: A Resampling-Based Method for Class Discovery and Visualization of Gene Expression Microarray Data* (`consensus4pdflatex.pdf`)
- Hennig, *Cluster-wise Assessment of Cluster Stability* (`clusta.pdf`)
- Yu et al., *Bootstrapping Estimates of Stability for Clusters, Observations and Model Selection* (`compstats_2019_yu.pdf`)

## 1. The Shared Problem

All three papers ask the same core question:

> If I perturb the data and run clustering again, do I get the same structure?

This question matters because unsupervised clustering has no ground-truth label by default. A clustering algorithm will usually produce clusters even when the data contain weak, ambiguous, or no real group structure. Stability is therefore used as a surrogate diagnostic: stable results are more trustworthy than unstable ones, but stability alone is not proof that a cluster is meaningful.

Think of the three papers as a progression:

1. **Monti et al.**: Are pairs of observations repeatedly grouped together across resampled runs?
2. **Hennig**: Is each cluster in the original clustering recovered after resampling?
3. **Yu et al.**: Can we estimate stability at three levels: whole clustering, cluster, and individual observation, while also selecting `k`?

## 2. Step-by-Step: What Each Paper Teaches

### Paper 1: Monti et al. - Consensus Clustering

**Main idea:** Run clustering many times on perturbed versions of the data, then summarize how often every pair of observations is assigned to the same cluster.

#### Step 1: Start with a dataset

You have observations:

```text
D = {e1, e2, ..., eN}
```

You choose:

- a clustering algorithm, such as hierarchical clustering, SOM, k-means, or model-based clustering;
- a resampling scheme, such as subsampling or bootstrapping;
- a set of candidate cluster numbers, for example `K = 2, 3, ..., Kmax`;
- a number of resampling iterations `H`.

#### Step 2: For each candidate `K`, repeatedly resample and cluster

For each `K`, Monti et al. repeatedly create perturbed datasets and cluster each one. Each run produces a connectivity matrix:

```text
M^(h)(i, j) = 1 if observations i and j are in the same cluster
            = 0 otherwise
```

Because resampling may omit some observations, they also track whether both observations appeared in a given resample.

#### Step 3: Build the consensus matrix

The consensus matrix entry `M(i, j)` is:

```text
number of times i and j were clustered together
/
number of times i and j both appeared
```

So:

- `M(i, j) = 1` means the pair is always together.
- `M(i, j) = 0` means the pair is never together.
- intermediate values mean unstable pair membership.

#### Step 4: Visualize the matrix

A good clustering gives a clean block-diagonal heatmap:

```text
high values inside clusters, low values between clusters
```

This is one of Monti et al.'s most important contributions: they turn cluster stability into a visual object. If the heatmap has clean square blocks, the cluster structure is stable. If it has fuzzy boundaries, unstable blocks, or many intermediate values, the chosen `K` or clustering method is questionable.

#### Step 5: Choose the number of clusters

Monti et al. compare consensus matrices across candidate `K` values. They use the distribution of consensus values:

- strong clustering: values concentrate near `0` and `1`;
- weak/noisy clustering: values spread through the middle.

They plot the empirical CDF of consensus values and examine the area under the CDF. The chosen `K` is where improvement levels off: increasing `K` no longer makes the consensus matrix cleaner.

#### What to remember

Monti et al. give you a **pairwise co-membership view** of stability. Their unit of analysis is the pair of observations.

Their practical message is:

> Do not trust a single clustering run. Resample, recluster, and inspect whether pairwise membership is stable.

### Paper 2: Hennig - Cluster-Wise Stability

**Main idea:** Stability should be assessed cluster by cluster, because one clustering can contain both stable and unstable clusters.

Monti et al. mainly summarize pairwise consensus and cluster number. Hennig asks a more local question:

> For a specific cluster in the original result, is there a similar cluster after resampling?

#### Step 1: Take the original clustering

Suppose your original clustering contains a cluster `C`.

Hennig treats this original cluster as the object to evaluate.

#### Step 2: Bootstrap the data

Draw a bootstrap sample, cluster it, and compare the original cluster `C` with the clusters found in the bootstrap sample.

Because bootstrapping samples with replacement, some original observations appear multiple times and some disappear. Hennig compares only the induced sets of original observations that are present in the bootstrap sample.

#### Step 3: Use Jaccard similarity

For two sets `C` and `D`, the Jaccard coefficient is:

```text
Jaccard(C, D) = |C intersect D| / |C union D|
```

Interpretation:

- `1`: same members;
- `0`: no overlap;
- around `0.5` or below: the original cluster is strongly dissolved or poorly recovered;
- high values, such as `> 0.75`, often indicate good recovery.

#### Step 4: Match the original cluster to the most similar bootstrap cluster

For original cluster `C`, Hennig computes the maximum Jaccard similarity between `C` and any cluster in the bootstrap clustering.

Repeat this across bootstrap runs, then average:

```text
cluster stability = mean of maximal Jaccard similarities across resamples
```

#### Step 5: Interpret carefully

Hennig's strongest warning is subtle but important:

> High stability does not automatically mean a cluster is meaningful.

Example logic:

- An inflexible algorithm may always produce one huge cluster.
- That huge cluster may be very stable.
- But it may be stable because of the algorithm's bias, not because the data contain a meaningful group.

On the other hand:

> Low stability is usually informative.

Low stability often means:

- the cluster is not a real structure;
- the boundary is ambiguous;
- the method is not robust for this dataset;
- the chosen model shape does not match the data.

#### What to remember

Hennig gives you a **cluster-level view** of stability. His unit of analysis is the cluster.

His practical message is:

> Do not ask only whether the whole clustering is stable. Ask which clusters are stable, which are unstable, and whether high stability is caused by real structure or by algorithmic rigidity.

### Paper 3: Yu et al. - Stability for Clusters, Observations, and Model Selection

**Main idea:** Extend bootstrap stability so it works at multiple levels: overall clustering, clusters, and individual observations.

Yu et al. explicitly build on limitations in earlier work, including Hennig's mean maximal Jaccard approach.

#### Step 1: Define two bootstrap schemes

Yu et al. distinguish two different questions.

**Scheme 1: Trust the original clustering**

Compare each bootstrap clustering against the original clustering.

Use this when:

- you believe the original clustering is a reasonable reference;
- you want confidence/stability around that specific result.

**Scheme 2: Do not fully trust the original clustering**

Compare bootstrap clusterings with each other and search for a more stable reference partition.

Use this when:

- the original clustering may be noisy;
- you want a more representative stable partition;
- you can afford more computation.

#### Step 2: Start with naive stability

Naive stability asks whether an observation keeps the same cluster label across bootstrap runs.

Problem:

Cluster labels are arbitrary. Cluster 1 in one run may correspond to Cluster 2 in another. So naive stability needs a mapping between clusters, usually by comparing centroids.

This becomes fragile when:

- one cluster splits into two;
- two clusters merge;
- clusters are nested or asymmetric;
- centroid matching is misleading.

#### Step 3: Use observation-wise Jaccard stability

Yu et al. avoid label-mapping problems by focusing on co-membership around each observation.

For observation `xi`, compare:

```text
C(xi): the set of observations clustered with xi in clustering C
D(xi): the set of observations clustered with xi in clustering D
```

Then:

```text
A(xi, C, D) = Jaccard(C(xi), D(xi))
```

This asks:

> Does observation `xi` keep the same neighborhood of cluster-mates?

This is more informative than asking whether its label stayed the same.

#### Step 4: Aggregate upward

Once every observation has a stability score, Yu et al. aggregate:

- **observation stability**: stability of each point;
- **cluster stability**: average observation stability inside a cluster;
- **overall stability**: average observation stability over all points.

This creates a clean hierarchy:

```text
observation stability -> cluster stability -> overall stability
```

#### Step 5: Select `k` using the least stable cluster

Yu et al. argue that overall average stability can hide problems. If `k` is too large, one true group may be randomly split, but the average may still look good.

So they use:

```text
Smin = average, across resamples, of the minimum cluster-wise similarity
```

In words:

> For each resample, find the weakest cluster. Then average that weakness across resamples.

This is conservative. It asks whether all clusters are stable, not just whether the average looks stable.

They recommend threshold-style interpretation, often around:

- `0.9` for well-separated or mildly overlapping clusters;
- `0.8` when boundaries are less clear.

#### What to remember

Yu et al. give you a **multi-level stability framework**. Their unit of analysis can be the point, the cluster, or the whole clustering.

Their practical message is:

> Stability is most useful when you can locate it: which observations are unstable, which clusters are weak, and which `k` produces the least fragile structure?

## 3. The Three Papers in One Table

| Dimension | Monti et al. | Hennig | Yu et al. |
|---|---|---|---|
| Main object | Pair of observations | Original cluster | Observation, cluster, whole clustering |
| Core question | Are two items repeatedly grouped together? | Is this original cluster recovered after resampling? | Does each point keep the same cluster neighborhood? |
| Main measure | Consensus matrix | Mean maximal Jaccard coefficient | Observation-wise Jaccard stability |
| Main output | Heatmaps, CDFs, selected `K` | Stability score for each cluster | Stability profiles, individual/cluster stability, selected `K` |
| Strength | Excellent visualization of global structure | Reveals stable and unstable clusters within one solution | Integrates model selection with local diagnostics |
| Main warning | Use CDFs and heatmaps together; not just a number | Stable clusters can still be meaningless | Thresholds and scheme choice affect interpretation |
| Best use case | Exploratory class discovery, especially gene expression | Validating individual clusters from any clustering method | k-means-style bootstrap stability with point-level interpretation |

## 4. Conceptual Link Between the Papers

The link is easiest to see as a change in the unit of stability.

```text
Monti et al.
pair-level stability:
Are i and j together?

        |
        v

Hennig
cluster-level stability:
Is cluster C recovered?

        |
        v

Yu et al.
observation-centered stability:
Does xi keep the same cluster neighborhood?
Then aggregate to cluster and overall levels.
```

The key methodological bridge is the **Jaccard idea**:

- Monti et al. use pairwise co-membership frequencies.
- Hennig uses Jaccard similarity between sets of cluster members.
- Yu et al. use Jaccard similarity between the neighbor sets around each observation.

So Yu et al. can be read as combining the spirit of both earlier papers:

- like Monti et al., they care about co-membership rather than raw labels;
- like Hennig, they care about local stability, not only global stability;
- unlike Hennig, they avoid maximal cluster remapping by defining a symmetric observation-wise Jaccard measure.

## 5. Important Tensions Between the Papers

### Tension 1: Global stability versus local stability

Monti et al. provide a global consensus matrix. This is powerful because you can see the whole structure. But a global picture may hide the fact that one cluster is stable and another is unstable.

Hennig makes this explicit: clusters in the same solution can have very different stability.

Yu et al. go further: even inside one cluster, boundary observations may be unstable while core observations are stable.

Resolution:

> Use global stability to see the structure, cluster-level stability to judge groups, and observation-level stability to identify boundary or ambiguous points.

### Tension 2: Choosing `k` versus validating a chosen clustering

Monti et al. are strongly concerned with selecting the number of clusters using consensus distributions and heatmaps.

Hennig is less focused on estimating `k`; he assumes you have a clustering and asks whether each cluster is stable.

Yu et al. explicitly connect stability back to model selection using `Smin`.

Resolution:

> If your task is model selection, use stability profiles across `k`. If your task is interpreting a specific clustering, inspect cluster-wise and observation-wise stability.

### Tension 3: Trusting the original clustering

Hennig evaluates clusters from the original clustering. Yu et al.'s Scheme 1 does something similar: the original clustering is the reference.

Yu et al.'s Scheme 2 relaxes this assumption. It searches among bootstrap clusterings for a more stable partition.

Resolution:

> If the original clustering is scientifically motivated or visually plausible, Scheme 1/Hennig-style validation is natural. If the original clustering may be arbitrary or noisy, Scheme 2 is more appropriate but computationally heavier.

### Tension 4: Stability as evidence versus stability as proof

All three papers use stability as evidence, but Hennig is clearest about the danger:

> Stable does not mean meaningful.

An algorithm can consistently produce a bad structure.

Resolution:

> Stability should be paired with visual inspection, subject-matter interpretation, and method diagnostics.

## 6. Cross-Paper Tension Inventory

```yaml
cross_paper_tensions:
  - pair_id: CP-001
    paper_a: "Monti et al. consensus clustering"
    paper_b: "Hennig cluster-wise stability"
    candidate_basis: "shared construct/outcome/measure"
    overlap_topic: "Using resampling to assess whether clusters are stable"
    a_finding: "Consensus matrix summarizes repeated pairwise co-membership and supports cluster number selection through matrix/CDF inspection."
    a_evidence_pointer: "Monti et al., Methodology, Sections 3.2-3.3"
    b_finding: "Mean maximal Jaccard evaluates stability of each original cluster separately."
    b_evidence_pointer: "Hennig, Section 2"
    pair_assessment: "conditional_difference"
    resolution_status: "resolved_in_synthesis"
    resolution_pointer: "Sections 3-5 of this guide"
    scholar_confirmation: "pending"

  - pair_id: CP-002
    paper_a: "Hennig cluster-wise stability"
    paper_b: "Yu et al. bootstrap stability"
    candidate_basis: "opposite finding direction"
    overlap_topic: "Whether maximal Jaccard cluster matching is sufficient for cluster-wise stability"
    a_finding: "Hennig uses the maximum Jaccard match between an original cluster and resampled clusters."
    a_evidence_pointer: "Hennig, Section 2"
    b_finding: "Yu et al. argue maximal Jaccard/remapping can be asymmetric and can overestimate or misrepresent stability; they use observation-wise symmetric Jaccard instead."
    b_evidence_pointer: "Yu et al., Introduction and Discussion"
    pair_assessment: "conditional_difference"
    resolution_status: "resolved_in_synthesis"
    resolution_pointer: "Sections 2 and 5 of this guide"
    scholar_confirmation: "pending"

  - pair_id: CP-003
    paper_a: "Monti et al. consensus clustering"
    paper_b: "Yu et al. bootstrap stability"
    candidate_basis: "shared RQ subtopic"
    overlap_topic: "Cluster number selection through resampling stability"
    a_finding: "Monti et al. select K by CDF/area progression and visual inspection of consensus matrices."
    a_evidence_pointer: "Monti et al., Section 3.3"
    b_finding: "Yu et al. select K using stability profiles and Smin, the minimum cluster-wise similarity across resamples."
    b_evidence_pointer: "Yu et al., Section 2.5"
    pair_assessment: "conditional_difference"
    resolution_status: "resolved_in_synthesis"
    resolution_pointer: "Sections 3 and 5 of this guide"
    scholar_confirmation: "pending"
```

Coverage note: 3 papers in corpus; 3 candidate pairs considered based on shared topic, shared construct, and explicit methodological critique. This is a scoped advisory scan, not exhaustive contradiction detection.

## 7. How to Read Them in Order

Recommended reading path:

1. **Monti et al. first**
   - Learn the intuition of resampling, consensus matrices, and heatmaps.
   - Focus on Sections 3.2 and 3.3.

2. **Hennig second**
   - Learn why a single global stability score is insufficient.
   - Focus on the Jaccard coefficient and the warning that high stability is not enough.

3. **Yu et al. third**
   - Learn the modernized multi-level framework.
   - Focus on Schemes 1/2, observation-wise Jaccard, and `Smin`.

## 8. Practical Checklist for Your Own Clustering Work

When applying these ideas to your own clustering problem:

1. **Run multiple candidate `k` values.**
   Do not pick `k` from one clustering run.

2. **Generate resampled datasets.**
   Bootstrap or subsample depending on the data and method.

3. **Recluster each resample.**
   Keep the clustering method fixed while assessing one method.

4. **Inspect global stability.**
   Use a consensus matrix or stability profile.

5. **Inspect cluster-wise stability.**
   Ask which clusters are robust and which are fragile.

6. **Inspect observation-wise stability.**
   Identify boundary points or points that frequently switch membership.

7. **Do not overinterpret high stability.**
   Stable clusters may be algorithmic artifacts.

8. **Treat low stability as a warning.**
   Low stability usually means the cluster boundary, method, or `k` needs scrutiny.

9. **Pair stability with domain meaning.**
   A cluster should be stable, interpretable, and useful for the research question.

## 9. One-Sentence Summary of Each Paper

- **Monti et al.**: Stability can be visualized and quantified by how often pairs of observations co-cluster across resampled runs.
- **Hennig**: Stability must be assessed cluster by cluster, because one clustering may contain both reliable and unreliable groups.
- **Yu et al.**: Bootstrap stability can be made more informative by measuring observation-wise Jaccard stability and aggregating it to clusters, whole clusterings, and model selection.

## 10. The Big Takeaway

The strongest combined lesson is:

> Cluster stability is not one number. It is a diagnostic system: global structure, cluster reliability, and observation-level ambiguity should be read together.

For your own work, the safest interpretation is:

```text
stable + interpretable + methodologically plausible = more credible cluster
unstable = investigate before trusting
stable but uninterpretable = possible algorithm artifact
```

