#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Emit a static CMOS unsigned array multiplier as a flat SPICE OP deck.

    python3 scripts/gen_c6288.py --bits 16 --a 0xbeef --b 0x1234 > mul.sp
    zams op mul.sp --threads 4

The product is p0 (LSB) through p(2*bits-1). The topology depends only
on the width. Inputs are independent voltage sources, suitable for sweeps.
"""
import argparse


class Array:
    def __init__(self):
        self.gates = 0

    def nand(self, left, right, out=None):
        """Four-transistor NAND, or a two-transistor inverter for tied inputs."""
        self.gates += 1
        tag = str(self.gates)
        out = out or "g" + tag
        mid = "s" + tag
        print(f"Mp{tag}a {out} {left} vdd vdd pm w=4u l=1u")
        if left == right:
            print(f"Mn{tag}a {out} {left} 0 0 nm w=2u l=1u")
        else:
            print(f"Mp{tag}b {out} {right} vdd vdd pm w=4u l=1u")
            print(f"Mn{tag}a {out} {left} {mid} 0 nm w=4u l=1u")
            print(f"Mn{tag}b {mid} {right} 0 0 nm w=4u l=1u")
        return out

    def half(self, x, y, out):
        # Keep the carry complemented so the full adder needs just one
        # more NAND to combine the two carry terms.
        bar = self.nand(x, y)
        total = self.nand(self.nand(x, bar), self.nand(y, bar), out)
        return total, bar

    def add(self, x, y, carry, total_out, carry_out):
        if carry is None:
            total, bar = self.half(x, y, total_out)
            return total, self.nand(bar, bar, carry_out)
        parity, generate_n = self.half(x, y, None)
        total, propagate_n = self.half(parity, carry, total_out)
        return total, self.nand(generate_n, propagate_n, carry_out)

    def multiply(self, width):
        # Each row retires its least significant sum bit. The remaining
        # sums and final carry are aligned with the next partial product.
        upper = []
        for row in range(width):
            print(f"* partial product row {row}")
            sums = []
            carry = None
            for col in range(width):
                last_row = row == width - 1
                out = f"p{row + col}" if last_row or col == 0 else None
                bar = self.nand(f"a{col}", f"b{row}")
                term = self.nand(bar, bar, out if row == 0 else None)
                if row == 0:
                    sums.append(term)
                    continue
                final = f"p{2*width-1}" if last_row and col == width-1 else None
                # The first addition has no prior high carry at the MSB.
                if col == len(upper):
                    total, carry = self.add(term, carry, None, out, final)
                else:
                    total, carry = self.add(term, upper[col], carry, out, final)
                sums.append(total)
            upper = sums[1:]
            if carry is not None:
                upper.append(carry)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=16, help="operand width (at least 2)")
    for name in ("a", "b"):
        parser.add_argument("--" + name, type=lambda s: int(s, 0),
                            help="unsigned input, decimal or 0x hex (default all ones)")
    args = parser.parse_args()
    if args.bits < 2:
        parser.error("--bits must be at least 2")
    inputs = []
    for value in (args.a, args.b):
        if value is None:
            value = (1 << args.bits) - 1
        if value < 0 or value.bit_length() > args.bits:
            parser.error("input does not fit the unsigned operand width")
        inputs.append(value)

    print(f"Zams {args.bits} x {args.bits} static CMOS array multiplier")
    # REUSE-IgnoreStart
    print("* SPDX-License-Identifier: Apache-2.0")
    # REUSE-IgnoreEnd
    print(".model nm nmos level=1 kp=200u vto=0.4 lambda=0.02")
    print(".model pm pmos level=1 kp=100u vto=-0.4 lambda=0.02")
    print("Vdd vdd 0 1.8")
    for bus, value in zip("ab", inputs):
        for i in range(args.bits):
            pin = f"{bus}{i}"
            print(f"V{pin} {pin} 0 {1.8 if value & (1 << i) else 0}")
    circuit = Array()
    circuit.multiply(args.bits)
    print(f"* {circuit.gates} static CMOS gates")
    print(".op\n.end")


if __name__ == "__main__":
    main()
