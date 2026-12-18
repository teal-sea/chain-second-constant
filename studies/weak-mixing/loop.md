# Does the dock four-cycle weight the two hub lines?

**No relative intensity follows from the reported closed spectrum.** A common phase preserves each norm. Even coherent interference across links needs a rule distinguishing the lines. The frozen text supplies no such rule for this cycle.

## Source

Line numbers refer to `compendium/tex/parts/`.

* **15-quantum-information.tex 256–268** (235.3–5). For 1692 registers the step generator is quotient times cycle index, with as many equally spaced levels as the cycle order. At a $(2,3)$ register the carrier datum is the **primitive** part of the transport-generator four-cycle spectrum, $\{i,-i\}$, present for W, Z and photon, absent for gluon. These are carrier eigenphases. No assignment of one sign to each line, spectral projectors in a line frame, ranks per phase or line overlaps is given. Four levels alone would not give their degeneracies. The hub-pair comparison agrees for only one carrier of four and already fails at W. The WW cap transport (one eigenvector of six) and dock record transport/completeness remain open.
* **15, 251–252, 278–288**. The 341 identity-matched path holonomies act on starting ends. Their exponents in twenty-fourths are $0,4,8,12,16,20$, excluding $6,18$. The explicit BA triangle starts on a qubit. Its cap projector columns give bases, with return $I$ at Z and X (eigenvalue 1 twice) and $\mathrm{diag}(1,-1)$ at XZ (one each). The swap $6\leftrightarrow18$ labels returned rays. Those labels are not return eigenvalues. Neither the 333 odd nor the 8 even paths count dock eigenmodes.
* **08-cell-4-2-weak.tex 102–110, 125–160, 172**. The roster chain $4–2–3–2–4$ has link measures $(8,6,6,8)$ and two middle docks. On the **$(2,4)$ hub leg** the passed clock and centre are $W=i\,\mathrm{diag}(1,-1,0,0)$ and $U=i\,\mathrm{diag}(2,2,0,0)$. Their trace product vanishes. Raw squared norms are 2 and 8, but the count convention weights both lines by one. Thus $I_W=I_U=28^2=784$ and $I_Z=I_W+I_U$. Orthogonality fixes addition, leaving the normalization choice visible across the six forms.
* **08, 411–428, 437–454, 461–464, 470–486**. The 17 whole and 14 cut hits among 36 pair letters, and $319=79+48(2)+42(3)+3(6)$ from record counts and gains, are different counts from phase multiplicities. The common office divisor $319^2$ cancels, giving $I_W/I_Z=1/2$ at count level. The identical library body offices including dark closure (178–190) instead have ratio one. The corner/depth overlaps of square $1/3$ and joined-web mixing cycle supply no projections of W or U onto dock modes.

## Extension only: grant coherent phases before squaring

Allow **every** schedule $q\in\{1,i,-1,-i\}^4$, even on the outer legs, and set
$$
F(q)=|8(q_1+q_4)+6(q_2+q_3)|^2.
$$
For either pair the sum is zero (4 ordered choices), $2r$ (one per fourth root $r$), or $(1+i)r$ (two per $r$). Taking both pairs independently and using $|8x+6y|^2=64|x|^2+36|y|^2+96\Re(x\bar y)$ gives all $16^2$ cases:

| $F$ |0|8|16|72|80|128|136|144|200|256|392|400|464|520|784|
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| schedules |16|16|4|32|16|32|16|16|32|16|16|8|16|16|4|

A shared schedule, global rephasing, conjugation or chain reversal gives equal intensities, hence half whenever nonzero (both dark gives $0/0$). In particular opposite primitive characters sampled at **any** integer powers are conjugates. With outer phases fixed to 1, equal primitive dock signs give $|16\pm12i|^2=400$, opposite signs give $256$. Giving W and U different sign patterns can split them, but swapping those patterns reverses the split with the same available spectrum. Holding W fully constructive likewise imposes a line choice.

For successive powers the primitive sum is $8+6i-6-8i=2-2i$, giving 8 for either sign. The trivial character gives 784 and the alternating character gives zero. Assigning the trivial character to W and a primitive one to U would give $I_U/I_W=1/98$, conditional on that extra assignment.

More generally grant a unitary $T^4=I$ and normalized line images $v_L$ in its space. For any common integer schedule $n_j$ and measures $a_j$ above, spectral orthogonality gives
$$
\left\|\sum_j a_j T^{n_j}v_L\right\|^2
=\sum_{r^4=1}\|P_r v_L\|^2 F((r^{n_j})_j),
\qquad P_r=\tfrac14\sum_{k=0}^3 r^{-k}T^k .
$$
The two primitive terms have identical response for every schedule. Even arbitrary mixtures confined to that sector cannot split the lines. Other sectors could do so through unequal projections onto classes $\{1\},\{-1\},\{i,-i\}$ with different responses. Ranks alone give only traces. A prediction needs a hub-to-dock identification fixing those overlaps (or a line-specific transport law), a link schedule and a coherent read rule preserving the orthogonal sum. None is fixed by the carrier phase datum.
