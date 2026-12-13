Biased shot and flicker noise diode
* Route the entire 1 mA through the junction for the intrinsic noise reference.
.options gmin=0
I1 0 out 1m
D1 out 0 junction
.model junction d(is=1p kf=1e-20 af=1)
.tran 1m 1
.end
