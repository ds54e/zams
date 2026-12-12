25 GHz forwarded-clock CDR and sub-picosecond time-to-digital converter
Vdd vdd 0 1
* 0.5 V rising threshold at n*40 ps + 603 fs (20 fs linear edges).
Vpilot pilot 0 PULSE(0 1 40.593p 20f 20f 12p 40p)
* Data crossings lag the pilot by 207, 393 and 287 fs in the measured UIs.
Vdata data 0 PWL(0 0 40.800p 0 40.820p 1 52p 1 52.02p 0
+ 80.800p 0 80.820p 1 92p 1 92.02p 0
+ 120.986p 0 121.006p 1 132p 1 132.02p 0
+ 160.880p 0 160.900p 1 172p 1 172.02p 0)
Rclock recovered 0 10k
.tran 0.5p 176p
.end
