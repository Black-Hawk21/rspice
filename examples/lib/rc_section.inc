* One RC section of a ladder, with a series resistor that depends on the
* section's position.
.func rpos(k) {k > 2 ? r0*2 : r0}
.subckt rcsec a b params: k=1 c=1n
R1 a b {rpos(k)}
C1 b 0 {c/k}
.ends rcsec
