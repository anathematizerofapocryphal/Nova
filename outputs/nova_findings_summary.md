# Nova project: what has been found so far

*Written 22 December 2026 by the incoming coordinator, revised 20:30 UTC against the container notes
on each branch. Everything here is computed, none of it measured. Confidence is low to medium
throughout.*

**How finished each number is.** A *rough reading* comes from a search that has not settled; a
*candidate* has settled but lacks its final check; only a *confirmed* number has had that check.
Almost nothing here is confirmed. A calculated barrier can fail a link but never prove one safe.

## The framework: a quantitative window per solvent

The project's most reusable product is a model that turns a solvent, a temperature and a genome length
into four numbers: the largest barrier a joining step may have, the smallest its decay must have, the
energy gap a reader needs to tell letters apart, and the drive a copy cycle must supply. For ammonia
at 240 K and a 3,760-letter genome: 76, 120, 23 and 34 kJ/mol. The working decay target throughout is
**103–118 kJ/mol**.

Two consequences shape everything. All four scale with temperature, so cold solvents demand weak links
and warm ones strong links — the constraints squeeze from opposite sides. And because the decay floor
sits near 120 kJ/mol in ammonia while ordinary chemistry in a reactive solvent often sits below it,
the project turns on decay barriers rather than binding energies.

## The strongest single result: charge protects a link

Ammonia attacking a carbon was computed three ways with one method. The neutral triester gave 93,
the anion 140, and the ion pair 137 kJ/mol measured from the correct reference. A negative charge on
the backbone is worth about **+46 kJ/mol** of protection, and pairing an ammonium ion to it gives back
only about 3 — below the threshold agreed in advance as meaning anything. The specific worry that
ammonia's low dielectric constant would let ions pair tightly and cancel the protection did not
materialise.

It is the most robust result here, because the project's main systematic error largely cancels in a
difference between numbers computed the same way. Two limits: all three are candidates, not confirmed;
and a solvent-model fault found later the same day may overcharge for pulling positive and negative
charge apart by tens of kJ/mol. Routes that build up charge may therefore have *lower* true barriers
than computed, against the usual upward correction. How far that reaches the +46 is not worked out.

## The second: one link resists ammonia with room to spare

The phosphazene link (P=N–P) gave a rough reading of 243 kJ/mol against a 103–118 target — roughly
double, and the only margin in the project comfortably exceeding the method's own error. Two caveats.
A computed barrier bounds only the route tested. And the acid-assisted route, which a quick scan
flagged as the dangerous one for this link, is **parked partway through its search**, not running: it
turned out to be the first of two steps rather than the decisive one.

## The result that changed the headline: the leading candidate failed

Phosphoramidate had looked best. Its barrier was measured on a simplified model, and when the real
repeating unit was used the figure fell to 64 kJ/mol, or about 84 with the most generous correction —
against a 103–118 target. At 64 a link would survive seconds; at 84, a few days. The cause is a
carbon carrying both an oxygen and a nitrogen, a pattern known to be fragile because the nitrogen's
lone pair helps the oxygen leave.

The mechanism was then revised, which matters more than the number. As the search settled, the
ammonia drifted off the carbon to merely touching it, while the chain's own hydrogen moved internally
and the link broke itself through a six-membered ring. So 64 stands as an upper bound, but the honest
description is **the link splits itself, with ammonia nearby**. That is worse than the first reading:
a self-splitting route this cheap would make the chain unstable outside ammonia too. A dedicated
calculation is running from much higher starting shapes, so the barrier may yet be respectable.

This produced the project's most transferable idea: a screening flag applied by eye, before any
compute. A linking carbon is suspect when it carries a nitrogen with a *free lone pair* plus a group
that leaves easily. Across the candidate set that gave eleven suspect carbons in phosphoramidate, one
in a mixed design — probably safer than it looks, since its nitrogen is committed to boron and cannot
push — and none in two backbones that contain no carbon at all.

The proposed repair separates the oxygen and nitrogen onto different carbons. Both of its
self-splitting risks cost roughly three times the ammonia route, so for a neutral chain they are ruled
out, and it lacks the hydrogen needed to split itself the original way. It is the most promising
untested idea on the board; a version that has lost a proton is unchecked.

## Boron–nitrogen: two routes passed, still not cleared

The aminoborane backbone contains no carbon at all, which exempts it from the failure above and makes
it the current folding lead. Two decay routes have passed, at about 123 and 183 kJ/mol. A third gave a
rough 160, but only in a version where a neighbouring unit gives no help; with that help the barrier
drops by an unknown amount, so it is open.

The route that matters most is uncomputed: the chain curling back into a small ring. This backbone is
known experimentally to do that, though every documented case needed an added reagent, so nothing
shows it happening unaided. It also requires a proton to be removed first, and that step gets
**easier** in a less acidic cell — the opposite of phosphoramidate's behaviour. Until it lands, the
lead candidate's largest risk is unmeasured.

## Folding: a hard negative, then a method rebuilt

Every folding verdict from the cheap methods was withdrawn, because the method would not hold a
molecule known from experiment to fold: three runs of three came apart. That invalidated a large block
of earlier work, including an apparent 55 kJ/mol preference for a folded shape, which proved to be a
property of frozen structures rather than of a folded state.

The replacement was pre-registered: the force field had to reproduce two liquid densities, two
rotation profiles and two stacking geometries, one repair attempt per item, all fixed in writing
before any data. It passed on 22 December, and the real test — whether a known folder holds its shape
in one solvent and loosens in another — is running now. The discipline matters as much as the result:
one profile passed its numerical test but had the wrong shape, and was repaired anyway.

## A cheap thermodynamic screen, and a surprise from it

Folding pays an entropy bill proportional to temperature. A 12-unit chain owes roughly 14–23 kJ/mol in
nitrogen at 77 K but 43–72 in ammonia at 240 K. **Holding a shape is about three times cheaper in the
cold liquids** — the same liquids whose chemistry has always looked least promising. The counterweight
is that a folded core needs groups the solvent dislikes, which are exactly what stop a chain
dissolving; cold also makes everything slow, so only easily-rotating backbones can fold there.

Measured gas solubilities, found hours later, weakened the designs built on this. Silicon- and
fluorine-based shells mix with methane worse than assumed; all-carbon shells do better. Ethane at 184 K
passes, methane at 111 K is marginal, nitrogen and carbon dioxide fail — though the method proved not
predictive against measured values, so nothing is discarded.

Asked which cold liquid actually works, the answer is none cleanly, with methane at 111 K the best
partial fit. Every dative link makes the chain more polar and apolar liquids tolerate little of that,
so at best one bond in three can be dative, more likely one in eight to thirty. Ethane dissolves these
chains best but its links come apart in about twenty seconds, which no copying rate can match. Links
also stick to each other, so link-rich chains would clump rather than fold, and the best letter-acids
bind the backbone's own bases more tightly than their letters.

## Other standing results

Information can be stored and copied without base pairing: crystal stacking sequences copy with high
fidelity, but almost nothing can read them into a molecular product, so the information is nearly mute.
A copper-and-magnesium reader works on paper, with a per-site error rate as low as 1e-11 in the best
case, but releasing the finished product fails — it is held far too tightly to come off when warmed.

The energy supply has thermodynamics but no kinetics: the three leading currency molecules are
favourable by 26 to 50 kJ/mol, and their first barrier calculations are hours from finishing.

Hydrogen fluoride is hostile thermodynamically but **undecided kinetically** — all three of its barrier
calculations proved not to have settled, and their "fails" verdicts were withdrawn. Sulfuric acid is
often misstated: no barriers were withdrawn, but the calculation needed to model its acidity failed
badly, errors reaching 110 kJ/mol. Hydrogen sulfide is the least hostile reactive solvent found.

A literature search for measured decay rates in ammonia found **none at all** for any candidate class.
Synthesis papers show only survival for hours at low temperature, bounding a barrier near 80 kJ/mol
against a 103–118 target, so no number of them settles anything. One stability study at or above room
temperature would settle more than every calculation here.

## How to read all of this

Almost every "pass" rests on a margin smaller than the method's own error, and several survived only
because someone re-checked them. A calculated barrier can fail a link but never prove it safe: it
bounds only the route tested. Most numbers here are upper bounds on one path, and should be read that
way.
