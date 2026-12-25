-- Scalar V4 controller fixture shared by GHDL and NVC. The DUT has no
-- knowledge of the analog waveform, the expected reset or the exchange times.
library ieee;
use ieee.std_logic_1164.all;
entity dut is
    port (good : in std_logic; rst_n : out std_logic);
end entity;
architecture rtl of dut is
begin
    rst_n <= @DRIVE@;
end architecture;

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use std.textio.all;
entity peer is end entity;
architecture wire of peer is
    signal good, rst_n : std_logic;
begin
    device: entity work.dut port map (good, rst_n);
    process
        constant protocol : string := "@VERSION@ ";
        constant offer : string := "@OFFER@";
        constant digest : string := "@DIGEST@";
        variable frame, reply, stamp : line;
        variable tick : unsigned(63 downto 0);
        -- S/D tag, 64-bit tick, port count, logic tag, width, aval, bval.
        constant tag : positive := protocol'length + 1;
        constant aval : positive := tag + 2 + 16 + 8 + 2 + 8 + 15;
        constant bval : positive := aval + 16;
    begin
        write(reply, offer);
        writeline(output, reply);
        flush(output);
        readline(input, frame);
        assert frame.all = digest severity failure;
        write(reply, digest);
        writeline(output, reply);
        flush(output);
        while not endfile(input) loop
            readline(input, frame);
            assert frame'length = aval + 16 severity failure;
            assert frame(1 to tag+1) = protocol & "53" severity failure;
            assert frame(tag+18 to aval-1) = "000000014c00000001000000000000000" severity failure;
            assert frame(aval+1 to bval-1) = "000000000000000" severity failure;
            assert frame(aval) = '1' or frame(aval) = '0' severity failure;
            assert frame(bval) = '1' or frame(bval) = '0' severity failure;
            stamp := new string'(frame(tag+2 to tag+17));
            hread(stamp, tick);
            deallocate(stamp);
            wait for to_integer(tick) * 1 ps - now;
            if frame(bval) = '1' then
                if frame(aval) = '1' then good <= 'X'; else good <= 'Z'; end if;
            else
                if frame(aval) = '1' then good <= '1'; else good <= '0'; end if;
            end if;
            wait for 0 ns;
            wait for 0 ns;
            frame(tag to tag+1) := "44";
            case rst_n is
                when '0' => frame(aval) := '0'; frame(bval) := '0';
                when '1' => frame(aval) := '1'; frame(bval) := '0';
                when 'Z' => frame(aval) := '0'; frame(bval) := '1';
                when others => frame(aval) := '1'; frame(bval) := '1';
            end case;
            writeline(output, frame);
            flush(output);
        end loop;
        wait;
    end process;
end architecture;
