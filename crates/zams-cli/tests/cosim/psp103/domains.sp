SG13G2 level translator and pass-transistor LDO with independent returns
.include "@MODELS@"
.include "@DEVICES@"
.option temp=27 tnom=27 reltol=1e-6 vntol=1e-9 abstol=1e-15 method=trap
* The 0.8 V source has a finite output resistance and a moving ground.
IssL 0 sl PWL(0 0.03 480p 0.03 540p 0.07 820p 0.07 880p 0.03)
RssL sl 0 1
Ilo sl supply 0.8
RloSrc supply sl 1
Rlo supply vl_src 4
Vcore vl vl_src 0
Clo vl sl 50f
IssH 0 sh 0.02
RssH sh 0 1
* Give the moving IO return a physical charge state at conductance jumps.
Csh sh 0 1f
* Error amplifier and PMOS pass device regulate vh around 1.8 V above sh.
Iin sh vin 2.1
Rin vin sh 1
Iref sh ref 1.8
Rref ref sh 1
Ibias sh gate 1.52
Rgate gate sh 1
Gamp sh gate vh ref 6
Xpass vh_src gate vin vin pf
Vio vh vh_src 0
Cout vh sh 200f
Rbleed vh sh 200k
Iload vh sh PWL(0 0 420p 0 425p 70u 600p 70u 605p 0)
* Low-voltage complementary gate drives switch a cross-coupled PMOS pair.
Xleft0 q a sh sh nf
Xright0 qb ab sh sh nf
Xleft1 q a sh sh nf
Xright1 qb ab sh sh nf
Xleft2 q a sh sh nf
Xright2 qb ab sh sh nf
Xleft3 q a sh sh nf
Xright3 qb ab sh sh nf
Xpl l qb vh vh pf
Xpr r q vh vh pf
Rl l q 25k
Rr r qb 25k
Cq q sh 2f
Cqb qb sh 2f
.tran 1p 1300p
.meas tran core_work integ p(vl, sl, Vcore)
.meas tran io_work integ p(vh, sh, Vio)
.end
