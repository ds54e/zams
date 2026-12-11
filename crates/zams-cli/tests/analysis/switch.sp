Controlled switch feeding a resistive load
Vrail rail 0 1
Vgate gate 0 1
Sload rail out gate 0 contact
.model contact sw(ron=1 roff=1meg vt=0.5 vh=0.25)
Rload out 0 1k
.end
