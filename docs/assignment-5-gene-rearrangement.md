# Assignment 5 – Gene rearrangement

## Assignment

The lecture explained gene rearrangement in B cells. This process lends itself well to simulation in code. You will receive the DNA sequences of a number of genes and rearrange them according to the rules of immunology.

- Use the **RSS regions** in front of and behind the **V, D and J segments**.
- When joining the V-D-J segments, add extra variation through **P-addition, N-addition and exonuclease trimming** (random, between 1–10 nucleotides).
- In your output, show **10 "functional" gene rearrangements** (at both DNA and protein level), and also show when a rearrangement is **non-functional**.

---

## Reference materials

| Resource | Use | Link |
| --- | --- | --- |
| Provided gene sequences | Input for your script | Course environment |
| IMGT | Reference for V/D/J segments and RSSs, extra sequences | <https://www.imgt.org> |
| Janeway's *Immunobiology*, chapter 5 | RSSs, 12/23 rule, P and N nucleotides | Textbook; 5th ed. free: <https://www.ncbi.nlm.nih.gov/books/NBK10757/> |
| Biopython | `Seq(...).translate()` for DNA → protein | <https://biopython.org> (`pip install biopython`) |
| Python `random` | Random segment choice and lengths | Standard library |

## How to complete it

1. **Read in the sequences** and find the RSS of each segment: heptamer (consensus `CACAGTG`), 12 or 23 bp spacer, nonamer (consensus `ACAAAAACC`). Search with a regex that allows a few mismatches, or use the positions if they are given.
2. **Apply the 12/23 rule:** a segment with a 12 bp spacer RSS only joins a segment with a 23 bp spacer RSS. For the heavy chain this gives D-J first, then V-DJ.
3. **Randomly pick** one V, one D and one J segment.
4. **Joining, at each junction:**
   - Cut off the RSSs.
   - **P-addition:** add the reverse complement of the last few bases of the segment end (palindrome, from the hairpin).
   - **Exonuclease trimming:** randomly remove 1–10 nt from the end.
   - **N-addition:** randomly add 1–10 nt (TdT, with a preference for G/C).
5. **Translate** the joined VDJ sequence to protein, starting from the start codon/reading frame of the V segment.
6. **Functional or not:** a rearrangement is functional if J stays in the same reading frame as V (in-frame) and the translation contains **no stop codon**. Otherwise it is non-functional (show why: frameshift or stop codon).
7. **Repeat** until you have 10 functional rearrangements. For every attempt print DNA, protein and status, and count how many non-functional attempts occurred in between (in theory about 2 in 3).
8. Use `random.seed(...)` so your output is reproducible.
