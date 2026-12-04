# 🌲 rapidtrees for Dummies

> No PhD in computer science required. This document explains, from the ground up, how `rapidtrees` works internally — from raw tree text to a distance number — using a concrete 7-taxon example throughout.

---

## Table of Contents

1. [What problem are we solving?](#1-what-problem-are-we-solving)
2. [Step 0 — The input: a Newick string](#step-0--the-input-a-newick-string)
3. [Step 1 — Splits: what a tree really *is*](#step-1--splits-what-a-tree-really-is)
4. [Step 2 — Numbering the leaves, once per run](#step-2--numbering-the-leaves-once-per-run)
5. [Step 3 — Fingerprints: a split as a 128-bit number](#step-3--fingerprints-a-split-as-a-128-bit-number)
6. [Step 4 — The DFS: folding one tree in a single pass](#step-4--the-dfs-folding-one-tree-in-a-single-pass)
7. [Step 5 — Canonicalization, for free](#step-5--canonicalization-for-free)
8. [Step 6 — Snapshot: one tree, ready to hand off](#step-6--snapshot-one-tree-ready-to-hand-off)
9. [Step 7 — Interning: from fingerprints to `u32` IDs](#step-7--interning-from-fingerprints-to-u32-ids)
10. [Step 8 — Computing RF on integers](#step-8--computing-rf-on-integers)
11. [Step 9 — Bulk pairwise: the dense kernel](#step-9--bulk-pairwise-the-dense-kernel)
12. [Step 10 — Naming the split: the clade table](#step-10--naming-the-split-the-clade-table)
13. [The full pipeline at a glance](#the-full-pipeline-at-a-glance)
14. [Cheat sheet: all representations](#cheat-sheet-all-representations)
15. [Where each piece lives in the source](#where-each-piece-lives-in-the-source)

---

## 1. What problem are we solving?

A phylogenetic tree is a hypothesis about how a set of species (called **taxa** or **leaves**) are related. When you run a Bayesian inference like BEAST, you get *thousands* of sample trees. You want to know how similar or different they are from each other.

The most common measure is the **Robinson–Foulds (RF) distance**. It counts how many "branch groupings" differ between two trees. Two identical trees have RF = 0. Two completely different trees have the maximum RF.

`rapidtrees` computes this for *all pairs* of trees in your dataset — potentially millions of comparisons — as fast as possible. The internal representations described in this document are what make that fast.

The headline constraint: with `T` trees you have `T(T−1)/2` pairs. At `T = 4000` that is eight million comparisons. Anything you do *per comparison* gets multiplied eight million times, so the whole design is about making a single comparison as close to free as possible — and doing all the real work once, up front.

---

## Step 0 — The input: a Newick string

Trees are written in **Newick format**: nested parentheses where leaves are species names and numbers after `:` are branch lengths.

We'll use two 7-taxon example trees throughout this whole document:

```text
Tree 1:  (((A,B),(C,D)),(E,(F,G)));
Tree 2:  (((A,B),(C,(D,E))),(F,G));
```

Visually:

```text
Tree 1                              Tree 2

         ┌── A                               ┌── A
      ┌──┤                                ┌──┤
      │  └── B                            │  └── B
   ┌──┤                                ┌──┤
   │  │  ┌── C                         │  │  ┌── C
   │  └──┤                             │  └──┤
   │     └── D                         │     │  ┌── D
───┤                               ────┤     └──┤
   │     ┌── E                         │        └── E
   └─────┤                             │
         │  ┌── F                      │  ┌── F
         └──┤                          └──┤
            └── G                         └── G
```

These trees agree on some groupings and disagree on others. Our goal: count exactly how many groupings differ (the RF distance).

> **Spoiler, so you can check the arithmetic as you read:** the answer is **RF = 4**, and between them these two trees contain **13 distinct splits**. Every worked number below is real output from the code, not hand-arithmetic.

---

## Step 1 — Splits: what a tree really *is*

Cut any internal branch of an unrooted tree and it falls into two pieces. The set of leaves on each side is a **split** (also called a bipartition), written `{A,B} | {C,D,E,F,G}`.

Here is the crucial simplification: **a tree is completely described by its set of splits.** Not by its node IDs, not by its drawing, not by the order the parentheses were written. Two trees are identical exactly when they have the same set of splits, and the RF distance is simply how many splits they *don't* share:

```text
RF(t1, t2) = |splits(t1) △ splits(t2)|        ( △ = symmetric difference )
           = (splits only in t1) + (splits only in t2)
```

For our two trees:

| Split | In Tree 1? | In Tree 2? |
| --- | :---: | :---: |
| `{A,B}` | ✅ | ✅ |
| `{F,G}` | ✅ | ✅ |
| `{C,D}` | ✅ | ❌ |
| `{E,F,G}` | ✅ | ❌ |
| `{D,E}` | ❌ | ✅ |
| `{C,D,E}` | ❌ | ✅ |

Two splits in Tree 1 only, two in Tree 2 only → **RF = 4**. ✅

Two kinds of split get special treatment:

- **Pendant edges** (`{A}`, `{B}`, …) — the branch leading to a single leaf. Every tree over the same taxa has all of them, so they never contribute to RF, and plain RF does not store them. They are kept for the *weighted* metrics, which need their branch lengths.
- **Trivial splits** — a split whose one side is everything-but-one-leaf is just a pendant edge seen from the other direction. It turns up where a rooted tree's root sits next to a leaf, and unrooting joins it to that leaf's pendant: its branch length is added to the pendant's, and it is not counted as a split of its own.

So the entire job reduces to: **turn each tree into its set of splits, then compare sets.** Everything that follows is about making both halves cheap.

---

## Step 2 — Numbering the leaves, once per run

Node IDs are assigned by the parser and differ between files — tree 1's "node 4" has nothing to do with tree 2's "node 4". Taxon *names* are the only stable identity.

So `rapidtrees` sorts the taxon names alphabetically once and assigns each a **bit index**:

```text
A→0   B→1   C→2   D→3   E→4   F→5   G→6
```

The important word is **once**. Every tree in a collection carries the same taxa (this is checked), so this table is a property of the *run*, not of any tree. Deriving it per tree would mean re-cloning and re-sorting the same seven names for every tree in the file — pure waste at 10 000 trees.

Two tables are built here and shared by every tree:

| Table | What it maps | Why it must be shared |
| --- | --- | --- |
| `leaf_index` | taxon name → bit index | Otherwise "bit 3" means different taxa in different trees |
| `labels` | bit index → random 128-bit label | Otherwise fingerprints (next step) aren't comparable |

---

## Step 3 — Fingerprints: a split as a 128-bit number

Here is the central trick of the whole library.

The obvious way to represent `{C,D}` is a **bitset**: one bit per leaf, `0b0001100`. That works, and it is what `rapidtrees` used to do. The problem is size. A bitset for `n` taxa is `⌈n/64⌉` machine words, so:

- combining two child sets costs `⌈n/64⌉` word-ORs, not one operation
- a tree with `n` leaves has ~`2n` nodes, so building one tree costs `Θ(n²/64)` work
- at 10 000 taxa that is 157 words per node, ~20 000 nodes, per tree

Instead, each taxon draws **one random 128-bit label** at the start of the run, and a group's **fingerprint** is the XOR of its members' labels:

```text
fingerprint({C,D}) = label[C] ⊕ label[D]
```

A fingerprint is a single `u128`. Combining two children is *one XOR*, regardless of taxon count. Building a tree drops from `Θ(n²/64)` to `Θ(n)`.

> 💡 **Why XOR and not a hash or an OR?** Because XOR has two properties nothing else does.
>
> 1. **It's associative and commutative**, so a subtree's fingerprint doesn't depend on the order you fold its children — exactly the property a *set* needs.
> 2. **It's its own inverse**, which makes complements free. If `total` is the XOR of all seven labels, then for any group `A`, `fingerprint(A′) = total ⊕ fingerprint(A)`. That is what Step 5 is built on, and an OR or a hash gives you nothing like it.

### The price: `rapidtrees` is no longer exact

Two *different* splits can in principle land on the same 128-bit value, and the code would then merge them. The chance is about `e² / 2¹²⁹` for `e` distinct splits in a run:

| Distinct splits `e` | Collision probability |
| --- | --- |
| 10 000 | `1.5 × 10⁻³¹` |
| 1 000 000 | `1.5 × 10⁻²⁷` |
| 100 000 000 | `1.5 × 10⁻²³` |

For scale, that last figure is roughly **nineteen orders of magnitude below** the rate at which the machine's own RAM flips a bit without telling you. Every run prints its own `e` and bound, so the guarantee is stated rather than assumed:

```text
Distinct splits e = 1056; collision bound e²/2¹²⁹ = 1.64e-33
```

The label table is seeded from a fixed constant, so this is not a source of run-to-run variation: the same input gives the same split IDs on every run and every machine.

---

## Step 4 — Reading the tree: folding it while the text goes by

No tree object is ever built. The reader (`snapshot/newick.rs`) walks the Newick text once, byte by byte, keeping a stack of the nodes still open. Each node accumulates three things:

| Field | Meaning |
| --- | --- |
| `fp` | the subtree's 128-bit fingerprint |
| `first` | where this subtree's leaves start in `leaf_order` |
| `size` | how many leaves are in the subtree |

`size` is worth pausing on. It's the leaf count, carried along for free — which means the "is this a pendant?" and "is this trivial?" tests in Step 6 are integer comparisons rather than a full-width popcount over a bitset. Keeping it is what stops the `⌈n/64⌉` cost sneaking back in through the filter.

The walk keeps its own stack rather than recursing, so a 3 000-leaf caterpillar tree cannot blow the call stack. Two things happen as the text goes by.

**A leaf name** takes the next free slot in `leaf_order`. Text order is pre-order, so:

```text
leaf_order = [0, 1, 2, 3, 4, 5, 6]      // for Tree 1: A B C D E F G
              ↑     ↑
              A     C
```

Because leaves are numbered *in traversal order*, every subtree occupies a **contiguous run** of `leaf_order`. That is why `first` + `size` is enough to name a leaf set later, with the tree itself long gone.

**A `)`** closes a node, and an internal node is just the XOR of its children:

```text
node({C,D}).fp    = acc[C].fp ⊕ acc[D].fp
node({C,D}).first = min(acc[C].first, acc[D].first)
node({C,D}).size  = acc[C].size + acc[D].size
```

One XOR, one `min`, one `+` per node. No allocation, no bitset, no popcount. The run-wide `total` is known before the first tree is read, so the canonical key of Step 5 is ready the moment the node closes.

The same pass does the rest of the per-tree work. Each leaf name goes through the TRANSLATE table and into the run's leaf index, which also checks the leaf set: an unknown, repeated, missing or unnamed taxon is an error there and then. `[...]` comments are skipped wherever they sit, including BEAST's habit of putting them between the colon and the number (`13:[&rate=0.71]16.04`), and labels on internal nodes are ignored.

This replaced parsing with phylotree, which built a `Tree` per input (a `String` for every name and every branch length, a `Node` with its own child vector per node) only for the walk above to read it once and drop it. That round trip was about three quarters of construction time on a posterior.

Each node then becomes a `Part` — one edge of the tree:

```rust
struct Part {
    key: Fingerprint,  // the canonical fingerprint (see Step 5)
    first: u32,        // where its leaves start in leaf_order
    size: u32,         // how many leaves
    length: f64,       // branch length of the edge above it
}
```

---

## Step 5 — Canonicalization, for free

A split has two sides, and different trees may hand you either one. Tree 1 gives you `{A,B}` from one node and `{C,D,E,F,G}` from another — **the same split**, seen from opposite ends. If they don't compare equal, RF is wrong.

The old bitset approach had to pick a side by convention (say, "the side without leaf 0") and physically flip the bitset when it guessed wrong — an `O(n)` operation, per node, per tree.

With XOR fingerprints it collapses to one line:

```rust
key = min(fp, fp ^ total)
```

Because `fingerprint(A′) = total ⊕ fingerprint(A)`, the two sides of a split give the two values `fp` and `fp ^ total` — in some order. Taking the `min` of the pair picks the same one no matter which side you started from. Both sides now produce an identical `key`, and **no leaf set was ever touched**.

Pendant edges are the one exception: they keep their raw fingerprint. Their complement takes the same key, `fp ^ total`, which is the missing leaf's own label, and is merged into them, so nothing else can collide with them — and at exactly two taxa, `min(h, h ^ total)` would collapse the two pendants onto each other.

---

## Step 6 — Snapshot: one tree, ready to hand off

A `Snapshot` is one tree's edges after filtering, canonicalizing and merging duplicates:

```rust
struct Snapshot {
    parts: Vec<Part>,       // post-order, duplicates merged
    leaf_order: Vec<u32>,   // traversal-order leaf indices
    leaf0_pos: u32,         // where leaf 0 sits in leaf_order (see Step 10)
    words: usize,           // ⌈n_leaves / 64⌉
}
```

Two things happen as each part is emitted:

1. **Sort out the trivial splits.** `size == 1` is a pendant (kept). `size == n − 1` is a pendant's complement, which takes the pendant's key for step 2 to merge. `size == n` splits nothing (dropped). All decided by integer comparison on `size`.
2. **Merge duplicates.** In a rooted binary tree both children of the root canonicalize to the *same* split; without merging, RF would come out inflated by 2 versus phangorn's `RF.dist(rooted=FALSE)`. When two parts merge, their branch lengths are summed, and when one of them is a leaf the merged part is that leaf's pendant. Those two children are the only way two parts of an ordinary tree can share a key, so the reader merges them directly. A unary node (one child) repeats its child's split too; that is rare, and the reader falls back to sorting the tree's parts by key and merging equal ones. In rooted mode the root's two children are different clades and stay apart. There a unary node's part is emitted straight after its child's, so merging neighbours is enough, and a unary root's only child is dropped, since it holds every taxon and a rooted tree has no root clade.

`Snapshot` is deliberately **short-lived**: built per tree, handed straight to the interner, dropped. Only its `leaf_order` can outlive it, and only in a run that has to name its splits (Step 10). Trees are processed in chunks sized to a memory budget, and never to fewer trees than there are threads, so peak memory stays near the *deduplicated* footprint instead of holding every tree's raw data at once.

The file is streamed the same way. A background thread reads it a tree at a time, each tree staying in the line it was read into, and a chunk's text is dropped as soon as the chunk is parsed. The input never has to fit in memory, which matters most for BEAST output, where the `[&...]` annotations are most of the bytes.

---

## Step 7 — Interning: from fingerprints to `u32` IDs

Across 4 000 trees the *same* splits recur constantly — that's what it means for trees to be similar. So each distinct split is assigned a `u32` **ID**, once.

The split table is cut into 256 **shards** by the low bits of the fingerprint, and every shard interns a chunk of trees at the same time as the others, on its own thread. A shard numbers the splits it has not seen in the order it meets them, walking the chunk tree by tree, and the shards are then numbered one after another. The IDs therefore depend on the trees alone, not on the thread count or the chunk size:

Pendant edges never reach a shard. Every tree has all of them, so the pendant of leaf `k` is split `k` outright, and the shards number the internal splits after them. Because a tree's pendants are `0..n` in every tree, no tree stores their IDs: it records how many it has and, for the weighted metrics, their branch lengths in leaf order. Plain RF keeps no pendants at all: every tree holds every one of them, so they cancel.

```text
split {A}          → ID 0     (pendants: one ID per leaf, A to G)
...
split {G}          → ID 6
split {C,D,E,F,G}  → ID 7     (the {A,B} split, stored as the side without A)
...
```

Each tree then becomes an `InternSnap` — two parallel arrays, nothing more:

```rust
struct InternSnap {
    pendants: u32,         // splits 0..pendants, the same in every tree, not stored
    split_ids: Vec<u32>,   // the internal splits, in part order
    lengths: Vec<f64>,     // the pendants' lengths in leaf order, then split_ids'
}
```

The interner matches a candidate on **both** its fingerprint and the cardinality of its smaller side. The cardinality is equal for both sides of a bipartition, so it costs one integer compare and rules out a slice of the collision space for free.

For our two trees the whole run has **13 distinct splits** (7 pendants + 6 internal), so, sorted, with the pendants (IDs 0 to 6) that every tree holds and none stores:

```text
tree 1: splits    = [0, 1, 2, 3, 4, 5, 6, 7,       10, 11, 12]
tree 2: splits    = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9,         12]
                                             ↑  ↑  ↑   ↑
                       held by one tree only — 4 splits → RF = 4
```

Two payoffs:

- **Memory.** A tree is now `~n_bip × 4` bytes instead of `~n_bip × ⌈n/64⌉ × 8`. The working set of a large analysis fits in L2 cache rather than needing DRAM — and cache misses, not instructions, are what dominate eight million comparisons.
- **Speed.** Comparing two splits is a single integer compare.

---

## Step 8 — Computing RF on integers

RF counts the splits one tree has and the other lacks, so with splits as integers it becomes a question about two lists of IDs. Line them up by ID:

```text
t1: [0, 1, 2, 3, 4, 5, 6, 7,       10, 11, 12]
t2: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9,         12]
                             ↑  ↑  ↑   ↑
```

IDs 10 and 11 are in `t1` only, 8 and 9 in `t2` only, and the other 9 are `shared`. Then

```text
RF = (len(t1) − shared) + (len(t2) − shared)
```

With `shared = 9`, `len = 11` each: `RF = 2 + 2 = 4`. ✅

The weighted metrics have the same shape, but instead of counting they accumulate over the `lengths` arrays:

| Metric | What it accumulates |
| --- | --- |
| **RF** | count of unshared splits |
| **Weighted RF** | `Σ \|length₁ − length₂\|` over the union of splits |
| **Kuhner–Felsenstein** | `√( Σ (length₁ − length₂)² )` over the union |

A split absent from one tree contributes as if its length there were `0.0`.

---

## Step 9 — Bulk pairwise: the dense kernel

One comparison is now cheap. Eight million of them still need care.

`rapidtrees` builds a `(n_trees × n_splits)` presence matrix once: one row per tree, one column per split ID, a set bit where the tree has that split. The lined-up lists of Step 8 are two rows of it. A row is a bit-packed word array, and

```text
RF(i, j) = popcount(row_i XOR row_j)
```

which handles 64 splits per instruction. A pair's cost is set by the width of the split table rather than by how much the two trees share, so the kernel is cheap on an MCMC posterior, where the trees are similar, the table is narrow and the matrix stays small. On a set of unrelated trees the table grows towards `n_trees × (n_taxa − 3)` splits, and the matrix widens with it.

Two further tricks keep the sweep short:

- **Column ordering.** Splits are sorted by how often they occur, and each tree records the first and last column it touches — so a pair's comparison can skip whole stretches of the matrix.
- **Dropping dead columns.** A split present in *every* tree cancels out of every RF distance, and a split present in only *one* tree can never be shared, so neither gets a column. Both still count towards each tree's own total. On a posterior the second group is most of the distinct splits.
- **Rare splits skip the rows.** A split held by fewer than 3 % of the trees gets no bit column either. It goes to a posting list, described in the next section, and each row counts those shared splits straight into its output. A bit column is cheap, but every pair pays for it whether or not either tree holds the split. On a posterior most shared splits are held by a handful of trees, so the lists take most of the width out of the sweep.

### The weighted metrics: dense where common, buckets where rare

WRF and KF carry a branch length per split, an `f64`, so they cannot pack 64 splits into a word. A dense row of lengths over every shared split would cost one element per split for every pair, and on a posterior most of those elements are zero: a split held by 3 trees out of 10 000 still gets a column that all 50 million pairs sweep.

So the columns are split by how many trees hold them:

| Held by | Where it goes | Cost |
| --- | --- | --- |
| at least a quarter of the trees | a dense column, swept like RF's rows | one element per pair |
| between 2 trees and a quarter | a **posting list**: the trees that hold it, with their lengths | `k²/2` additions for `k` holders |
| one tree only | nowhere — it can never be shared | folds into that tree's own total |

A posting list is HashRF's bucket. Row `i` walks tree `i`'s posted splits, and for each one adds `overlap(length_i, length_j)` into cell `j` for every later tree `j` on the list, straight into the output row. The dense columns are then swept and added on top. A bucket of `k` trees costs `k²` — ruinous for a split every tree holds, and exactly why only the rare splits go there.

Every kernel lays the trees out a block at a time. A block's rows and posted splits are worked out in parallel, and then its trees are added to the posting lists in tree order, which keeps every list ascending without a sort. Once every tree is in, one pass over the lists in column order hands each tree its own posted splits, so those come out in column order too, again without a sort, and laying the trees out takes time linear in the splits they hold. A posting list holds exactly the trees that hold its split, so the split counts size every list before any tree is read, and no tree's splits are ever gathered twice. When the caller is done with the collection — the CLI, and the Python calls that return only a matrix — the kernel is handed the trees (`Snapshots::into_pairwise_*`) and drops each block once it is laid out, so the trees and the rows built from them are never held whole together.

Two details keep the answer exact. The dense sweep runs eight independent running sums in a fixed order, so the compiler can vectorise it without changing the result. And each tree sums its posted splits in column order, the same order its shared terms are added in, so two identical trees cancel to exactly `0.0` however their Newick listed the children.

The dense sweep is tiled. A pair reads two rows of `n_dense` lengths, and a row of a wide tree is too long to stay in cache, so sweeping the pairs one at a time reads every row from memory once per pair and leaves the cores waiting on memory bandwidth. A task instead fills eight rows of the matrix, holding four of the other rows against them at a time and streaming 512 columns per pass, so each row's stretch of columns is read once per tile. Each pair still keeps its own eight running sums and adds its terms in the order above, so the tiles change the speed and not one bit of the answer.

### Tuning the boundary

RF draws the same line between dense columns and posting lists, at a lower share, since a dense RF column costs a bit rather than an `f64`. The defaults were tuned on simulated posteriors. `RAPIDTREES_RF_DENSE_SHARE` (default `0.03`) and `RAPIDTREES_WEIGHTED_DENSE_SHARE` (default `0.25`) override them, for re-tuning on other data or hardware, in the CLI and the Python package alike. They change the speed only, never a distance.

---

## Step 10 — Naming the split: the clade table

If fingerprints replaced bitsets everywhere, what says *which taxa* a split actually names?

Not the fingerprint. It's a one-way summary — you cannot read `{C,D}` back out of a `u128`. And you need that answer: `presence.mean(axis=0)` gives you "split 4711 is in 87% of trees", which is useless until you can say that split 4711 *is* `{C,D}`. Clade-frequency and consensus-tree diagnostics live on exactly this.

So the run keeps one **clade reference table**, and it copies no leaf set at all. A split's leaves already sit in a contiguous run of its tree's `leaf_order` (Step 4), so the table keeps every tree's `leaf_order` and gives each **distinct split** three numbers:

```text
(tree, first, size)   →   leaf_orders[tree][first .. first + size]
```

`tree` is the first tree that held the split. Recording a new split is three pushes, whatever the size of its clade, and a split seen again records nothing. Pendants need no entry at all: split `k` is `{k}`.

```text
Old bitset-DFS     built a leaf set once per node, per tree      (~2n × T)
Leaf-index table   copied a leaf set once per distinct split     (Σ size)
Today              copies none: 12 bytes per distinct split      (e)
```

### Why a reference, not a copy

Two layouts came before this one, and each grew with something it should not.

**One bit per leaf.** A bit-packed set costs `⌈n/64⌉` words **whether it names three taxa or three thousand**, so the table grows as `e × n`.

**One list of leaf indices per split.** That costs `size × 4` bytes, which looks cheap because most clades of a tree are small. But the canonical side of a split is not its smaller side. It is the side without leaf 0, and on the ladder-like trees a BEAST run samples, that side can be a large share of the taxa. The table drifts back towards `e × n`.

The reference table costs

| What | Bytes |
| --- | --- |
| every tree's `leaf_order` | `T × n × 4` |
| one `(tree, first, size)` per distinct internal split | `(e − n) × 12` |

and neither line multiplies splits by taxa. The price is the first line: it is paid per tree, even in a run whose trees share nearly every split, where a copy per distinct split would have been smaller. It is about what each tree's own `u32` split IDs already cost (Step 7), so it adds to the collection without ever dominating it.

### The complement bit

The canonical side excludes leaf 0. When a split's run *holds* leaf 0, the canonical side is everything outside the run: `leaf_orders[tree][..first]` followed by `leaf_orders[tree][first + size..]`. Bit 31 of the `tree` entry says so, which is why a run that keeps this table is limited to 2³¹ trees.

Deciding it costs no scan. Each `Snapshot` notes where leaf 0 landed in its `leaf_order` (`leaf0_pos`), so "does this run hold leaf 0" is two integer compares. Rooted runs never set the bit: a rooted clade is the subtree as read.

### Two ways out

The table leaves the library in one of two formats, chosen by `clade_format`:

| `clade_format` | What Python gets | Bytes |
| --- | --- | --- |
| `"packed"` (default) | one bit-packed row per split | `e × ⌈n/8⌉` |
| `"clade_refs"` | the table as it is: the leaf orders and three `u32` arrays | `T × n × 4 + (e − n) × 12` |

Bit packing therefore happens only at the very edge: `build_bipartition_bytes` walks each reference and packs a row on its way out, because that is the wire format `np.unpackbits` expects. Nothing upstream of that ever sees a bit. `"clade_refs"` skips even that, and wins on size once the run has many distinct splits per tree, which is what many taxa usually bring.

### The one subtlety: column order

Packed export columns are sorted so the same tree set always yields the same column indices. That order was defined by comparing packed `u64` words, and it has to stay *exactly* the same or every caller's column indices shift under them.

Word comparison runs low-to-high, and each word is compared by value — so the **lowest differing word** decides, and within it the **highest differing bit**. Those pull in opposite directions, which makes one case counter-intuitive:

```text
{63}  vs  {64}   →   {63} is GREATER
```

Leaf 63 is the top bit of word 0; leaf 64 is the bottom bit of word 1. Word 0 is compared first and `{64}` has nothing there, so it loses. `cmp_packed` reproduces this from two index runs without packing anything, and a test checks it against real packed bits over every subset of a 3-word universe.

That is the `"packed"` order. `"clade_refs"` does not sort: its columns are the split IDs themselves, the tips at `0..n` and then the internal splits as the interner numbered them (Step 7). A split's ID follows from where the split was first seen, so this order belongs to the trees *in the order they were given*: the same trees in another order, or a subset of them, number their columns differently. Match columns across two such calls by leaf set, never by index.

### The export for our example

Decoded — note the canonical side always excludes leaf 0 (`A`):

```text
  col  0: {A}          in t1 ✓  t2 ✓      col  7: {C,D,E}    in t1 ✗  t2 ✓
  col  4: {C,D}        in t1 ✓  t2 ✗      col 10: {F,G}      in t1 ✓  t2 ✓
  col  6: {D,E}        in t1 ✗  t2 ✓      col 11: {E,F,G}    in t1 ✓  t2 ✗
                                          col 12: {C,D,E,F,G} in t1 ✓  t2 ✓
```

That last row is the `{A,B}` split — exported as its complement, because the canonical side is the one without leaf `A`. Taking that complement costs no set arithmetic either: leaves are numbered in traversal order, so a subtree owns a contiguous run of `leaf_order` and everything *else* is simply the rest of the array.

---

## The full pipeline at a glance

```text
  "(((A,B),(C,D)),(E,(F,G)));"
            │
            │  [newick]  one pass over the text:
            │            leaf name → TRANSLATE, leaf check, leaf_order slot
            │            ')'       → fp = XOR of children
            │            key = min(fp, fp ^ total)
            ▼
    Snapshot { parts, leaf_order }                   ── per tree; parts dropped after interning
            │
            │  [intern]  dedupe by (fingerprint, smaller-side size)
            │            assign u32 IDs, 256 shards in parallel
            │            record ONE (tree, first, size) per new split,
            │            keep the tree's leaf_order for it to point into
            ▼
    InternSnap { split_ids, lengths }                ── per tree, KEPT
            │
            ├──[distances]── one dense row per tree    →  RF / WRF / KF matrix
            │
            └──[export]───── presence matrix, branch-length matrix,
                             bipartition bytes or
                             clade reference table        →  Python / NumPy
```

The shape to remember: **all the expensive work happens once per tree, and everything in the `T(T−1)/2` loop is integer arithmetic.**

---

## Cheat sheet: all representations

### Persistent (live in `Snapshots` for the whole run)

| Structure | Type | Size | Purpose |
| --- | --- | --- | --- |
| `snapshots` | `Vec<InternSnap>` | `T × n_bip × 4 B` (+ `× 8 B` with lengths) | one tree = its `u32` IDs |
| `clade_refs` | `CladeRefTable` | `T × n × 4 B` + `12 B` per distinct internal split | which taxa each split names — **export only** |
| `leaf_names` | `Vec<String>` | `n` strings | alphabetical taxon names |

### Transient (built per tree, then dropped)

| Structure | Lifetime | Purpose |
| --- | --- | --- |
| `Open` | one node | `(fingerprint, first, children)` while its children are read |
| `Part` | one edge | `(key, first, size, length)` |
| `Snapshot` | one tree | all `Part`s, deduplicated; its `leaf_order` moves into `clade_refs` when bipartitions are kept |

### The two run-wide tables

| Table | Built | Purpose |
| --- | --- | --- |
| `leaf_index` | once per run | taxon name → bit index |
| `labels` | once per run | bit index → random 128-bit label |

### What `Retain` controls

Not every path needs everything, and both extras cost real work:

| Path | `lengths` | `bipartitions` |
| --- | :---: | :---: |
| `pairwise_rf_from_newick_iter` | ✗ | ✗ |
| `pairwise_wrf` / `pairwise_kf` | ✓ | ✗ |
| any `*_with_snapshots_*` | ✓ | ✓ |
| CLI | ✓ | ✓ |

---

## Where each piece lives in the source

| Module | Holds |
| --- | --- |
| `snapshot/fingerprint.rs` | the two run-wide tables, and the `Fingerprint` type |
| `snapshot/newick.rs` | the reader: Newick text straight to a `Snapshot` |
| `snapshot/build.rs` | `Part` and `Snapshot`, what one tree becomes |
| `snapshot/intern.rs` | `Interner`, `InternSnap` — dedupe to `u32` IDs, in parallel shards |
| `snapshot/export.rs` | the flat byte buffers Python reads |
| `snapshot/mod.rs` | `Snapshots`, the construction pipeline, `Retain` |
| `distances/rf.rs` | RF over dense bit-rows plus posting lists |
| `distances/weighted.rs` | WRF / KF over dense columns plus posting lists |
| `distances/layout.rs`, `postings.rs`, `boundary.rs`, `matrix.rs` | what both share: the column map, posting lists, the dense/posting cutoff, the symmetric fill |
| `snapshot/clades.rs` | the export-only clade reference table, and the packed column ordering |
| `io/reader.rs` | NEXUS/Newick file reading, streamed a tree at a time: tree lines, TRANSLATE, burn-in |
| `io/nexus.rs`, `annotations.rs`, `format.rs` | NEXUS primitives, `[&...]` stripping, format detection |
| `io/load.rs`, `write.rs` | `read_trees`, `read_tree_file`, `write_matrix_tsv` |
| `api/` | PyO3 bindings — glue only, no computation |
