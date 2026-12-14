# Ligand-field genome (review 2, proposal A): paper test, first pass

Script: redox_lock.py, output redox_lock.out. All potentials and exchange rates are aqueous, from memory.

1. **Redox potential alone cannot pair letters one-to-one.** A node strong enough to oxidise letter X oxidises every
   letter with a lower potential. That gives a nested code, not a complementary one. The review's sketch quietly assumed
   one-to-one selection.
2. **The only purely redox route to one-to-one pairing is Marcus rate matching** (inverted region). It needs a small
   reorganisation energy (λ ≤ 0.5 eV) and letters ≥ 0.6 V apart for errors ≤ 3e-4 (4 letters, 240 K).
   With λ = 0.8 eV the same spacing gives ~1e-2.
3. **Only two common metals give an inert locked state:** Cr(III) (d3, 34 RT contrast) and low-spin Co(III) (29 RT).
   Fe(III) is too labile (10 RT, fails the 13.8 RT rule), and Mn(III) is labile too. Ru/Rh/Ir/Pt would work but are rare.
   So the realistic alphabet is binary (Cr, Co), about 0.5 V apart (Cr -0.41, Co-ammine +0.10).
4. **Co(II)/Co(III) has a large reorganisation energy** because of the high-spin to low-spin change, which
   undermines rate matching for Co. Selectivity would have to come mostly from binding preference
   (hard/soft bridge end, ligand-field site preference), with redox only as the lock.

Verdict so far: the lability-lock idea (mismatches stay labile and fall off) is sound and has a large margin. Redox-based
*selection* is weak. Next test: site-binding preferences of Cr(II) vs Co(II) for N- vs S-bound thiocyanate and for
cyanide C/N ends (angular-overlap LFSE plus HSAB), to see if binding gives ≥ 6 RT discrimination.
