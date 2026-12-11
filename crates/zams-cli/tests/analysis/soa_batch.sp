Independent SOA limits on a supply and load
Vrail rail 0 2
Rload rail 0 1k
.param maxv=2
.soa V(0, rail) limit={maxv}
.soa I(Vrail) 1m
.soa V(0, rail) 1.5
.tran 10n 100n
.end
