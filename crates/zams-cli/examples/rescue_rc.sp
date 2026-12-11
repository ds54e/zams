Four-bit SAR demo with a settling-limited DAC
* The CLI drives vin directly and dac through a 1 kOhm output resistance.
Rpath dac settled 120
Cload settled 0 1p
Rinput vin 0 1meg
.tran 10p 20n
.end
