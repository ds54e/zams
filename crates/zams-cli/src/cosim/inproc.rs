//! Synchronous V4 exchanges for Rust digital hosts. Inputs are wire Sense
//! frames (the signals driving the DUT), replies are wire Drive frames. Both
//! use layout order. A batch is appropriate only when all its inputs are
//! already known. Use a single tick for immediate feedback.
//!
//! Frame and plane storage belongs to the caller on input and to the bridge
//! on output. Once the largest batch has warmed up, successful exchanges
//! allocate nothing in the bridge. It reuses the reply lists and written
//! flags. For Sense and Drive, `validate` and `check_ports` walk borrowed
//! slices and check scalar fields. Only errors allocate diagnostics.
//! [InProcScratch::write] moves values with
//! `mem::replace`, so a host can rotate existing logic planes through a
//! preallocated pool without cloning or growing any buffers.

pub use zams_api::SvTick;

// Share the standalone runner's actual types, validation and codec without
// adding its workspace to the dependency graph. See tests/v0240_runner_v4.rs.
#[path = "layout.rs"]
pub mod layout;
#[path = "../../../../tools/zams-cosim-runner-core/src/transport.rs"]
pub(crate) mod wire;
#[path = "../../../../tools/zams-cosim-runner-core/src"]
mod runner {
    // Shared codec sources inherit this host's Send + Sync error type.
    use super::Result;
    // The standalone transport is exercised only by the parity tests.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) mod bridge;
    pub mod wire_v4;
    pub mod wire_v4_batch;
}
#[cfg(test)]
pub(crate) use runner::bridge;
pub use runner::{wire_v4, wire_v4_batch};
use wire_v4::ProtocolCapabilities;
pub use wire_v4::{FrameV4, LogicVector, NortonNet, PortValue, PortValue as DriveSignal};
use wire_v4_batch::{MAX_BATCH, MAX_BINARY};

pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// Port numbers are indices in the corresponding V4 binding list.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Port {
    Logic(u32),
    Real,
    /// Absolute conductance and current, without rails or capacitance.
    Norton,
    /// Five-word EEnet with fixed capacitance (binary64 bits).
    Ee(u64),
}

impl Port {
    /// Recover the ordered Sense and Drive bindings from a negotiated
    /// [layout::offer]. Only plain tick exchanges are supported here.
    pub fn from_layout(offer: &str) -> Result<(Vec<Self>, Vec<Self>)> {
        let mut fields = offer.split(' ');
        let header = std::array::from_fn(|_| fields.next());
        let [Some(layout::VERSION), Some("07" | "17"), Some(quantum), Some("0" | "1")] = header
        else {
            return Err("unsupported V4 tick layout".into());
        };
        quantum.parse::<std::num::NonZeroU64>()?;
        let (mut inputs, mut outputs) = (Vec::new(), Vec::new());
        for field in fields {
            let mut parts = field.split(':');
            let binding = std::array::from_fn(|_| parts.next());
            let [Some(names), Some(dir), Some(kind), Some(width), Some(cap), None] = binding else {
                return Err("invalid V4 binding".into());
            };
            let ports = match dir {
                "I" if outputs.is_empty() => &mut inputs,
                "O" => &mut outputs,
                _ => return Err("invalid V4 port direction or order".into()),
            };
            if cap.len() != 16
                || !cap.bytes().all(|b| b.is_ascii_hexdigit())
                || names.split(',').any(str::is_empty)
            {
                return Err("invalid V4 binding".into());
            }
            let cap = u64::from_str_radix(cap, 16)?;
            // Both use N:320. Five names distinguish a zero-capacitance
            // EEnet from the two-word Norton binding.
            ports.push(
                match (kind, width.parse::<u32>()?, cap, names.split(',').count()) {
                    ("L", width @ 1.., 0, 1) => Self::Logic(width),
                    ("R", 64, 0, 1) => Self::Real,
                    ("N", 320, 0, 2) => Self::Norton,
                    ("N", 320, _, 5) => Self::Ee(cap),
                    _ => return Err("invalid V4 binding".into()),
                },
            );
        }
        batch_limit(&inputs)?;
        batch_limit(&outputs)?;
        Ok((inputs, outputs))
    }

    fn accepts(self, value: &PortValue) -> bool {
        match (self, value) {
            (Self::Logic(width), PortValue::Logic(bits)) => width == bits.width(),
            (Self::Real, PortValue::Real(_)) => true,
            (Self::Norton, PortValue::Norton(n)) => {
                n.up.to_bits() == 0 && n.down.to_bits() == 0 && n.cap.to_bits() == 0
            }
            (Self::Ee(cap), PortValue::Norton(n)) => n.cap.to_bits() == cap,
            _ => false,
        }
    }

    fn zero(self) -> Result<PortValue> {
        Ok(match self {
            Self::Logic(width) => {
                let plane = vec![0; width.div_ceil(64) as usize];
                logic_value(width, plane.clone(), plane)?
            }
            Self::Real => PortValue::Real(0.),
            Self::Norton => PortValue::Norton(NortonNet::OPEN),
            Self::Ee(cap) => PortValue::Norton(NortonNet {
                cap: f64::from_bits(cap),
                ..NortonNet::OPEN
            }),
        })
    }
}

fn logic_value(width: u32, aval: Vec<u64>, bval: Vec<u64>) -> Result<PortValue> {
    #[cfg(test)]
    let buffers = [&aval, &bval].map(|v| (v.as_ptr(), v.capacity()));
    let bits = LogicVector::new(width, aval, bval)?;
    #[cfg(test)]
    assert_eq!(buffers, plane_storage(&bits));
    Ok(PortValue::Logic(bits))
}

// LogicVector exposes only immutable slices. Check at ownership transfer
// above that each slice spans its original Vec's full capacity. Rotation
// only moves the owner, so these lengths remain the recorded capacities.
#[cfg(test)]
fn plane_storage(bits: &LogicVector) -> [(*const u64, usize); 2] {
    let (a, b) = bits.planes();
    [a, b].map(|p| (p.as_ptr(), p.len()))
}

// wire_v4_batch::check_legacy_size and values::put_values are private.
// Mirror their fields without allocating a sample frame. MAX_BINARY already
// accounts for the text prefix and hex expansion. The binary header and CRC
// are outside that payload budget. The boundary test exercises both counts.
fn tick_bytes(ports: &[Port]) -> Result<usize> {
    const TAG: usize = size_of::<u8>();
    const TIME: usize = size_of::<u64>();
    const LEGACY: usize = TAG + TIME + size_of::<u32>();
    let mut bytes = 0;
    for &port in ports {
        bytes += TAG
            + match port {
                Port::Logic(0) => return Err("zero V4 logic width".into()),
                Port::Logic(width) => {
                    size_of::<u32>() + size_of::<[u64; 2]>() * width.div_ceil(u64::BITS) as usize
                }
                Port::Real => size_of::<f64>(),
                Port::Ee(bits)
                    if !f64::from_bits(bits).is_finite() || f64::from_bits(bits) < 0. =>
                {
                    return Err("invalid V4 EEnet capacitance".into())
                }
                Port::Norton | Port::Ee(_) => size_of::<[f64; 5]>(),
            };
        if bytes + LEGACY > MAX_BINARY {
            return Err("oversize V4 frame".into());
        }
    }
    let count = if ports.len() < u8::MAX as usize {
        size_of::<u8>()
    } else {
        size_of::<u32>() // 0xff and a 24-bit count
    };
    Ok(TIME + count + bytes)
}

fn batch_limit(ports: &[Port]) -> Result<usize> {
    // One byte in the binary payload carries the batch tick count.
    Ok(MAX_BATCH.min((MAX_BINARY - size_of::<u8>()) / tick_bytes(ports)?))
}

/// One tick's preallocated reply slots. The bridge publishes only complete
/// replies, ordered by tick and then port, independent of host write order.
pub struct InProcScratch<'a> {
    values: &'a mut [PortValue],
    written: &'a mut [bool],
    error: Option<&'static str>,
}

impl InProcScratch<'_> {
    /// Write each output exactly once on the final delta. Returns the previous
    /// contents of this batch slot for reuse, initially the port's zero value.
    pub fn write(&mut self, port: usize, value: PortValue) -> Result<PortValue> {
        let error = match self.written.get_mut(port) {
            None => "unknown V4 Drive port",
            Some(true) => "duplicate V4 Drive port",
            Some(flag) => {
                *flag = true;
                return Ok(std::mem::replace(&mut self.values[port], value));
            }
        };
        // A host ignoring a failed write cannot publish a valid-looking reply.
        self.error = Some(error);
        Err(error.into())
    }

    fn settle(
        &mut self,
        host: &mut impl InProcDigitalHost,
        tick: SvTick,
        drives: &[DriveSignal],
    ) -> Result<()> {
        self.written.fill(false);
        for delta in 0..MAX_DELTAS {
            let state = host.step(tick, delta, drives, self)?;
            if let Some(error) = self.error {
                return Err(error.into());
            }
            if state == Delta::Settled {
                if self.written.contains(&false) {
                    return Err("missing V4 Drive port".into());
                }
                return Ok(());
            }
            if self.written.contains(&true) {
                return Err("V4 Drive before settlement".into());
            }
        }
        let time = format!("tick {}", tick.0);
        let detail = crate::oscillation::detail(&time, MAX_DELTAS, host.oscillation_samples());
        Err(format!("COSIM-OSC: cosim drives did not settle at {time}\n{detail}").into())
    }
}

/// A delta is local to the DUT. Only the settled sample crosses the boundary.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Delta {
    Again,
    Settled,
}

pub use crate::oscillation::MAX_DELTAS;

pub trait InProcDigitalHost {
    /// Called only on exhaustion. Hosts can supply the recent 01xz sequence
    /// for each named pin without publishing an intermediate Drive frame.
    fn oscillation_samples(&self) -> Vec<(&str, String)> {
        Vec::new()
    }

    /// Deliver the simultaneous input vector on delta zero. Further calls at
    /// this tick settle internal events without reapplying clock edges.
    fn step(
        &mut self,
        tick: SvTick,
        delta: u32,
        drives: &[DriveSignal],
        reply: &mut InProcScratch<'_>,
    ) -> Result<Delta>;
}

/// One stream and its digital state. An error after submission is terminal:
/// the DUT may already have advanced, so recovery requires a fresh host.
pub struct InProcBridge<'a, H> {
    host: H,
    inputs: &'a [Port],
    outputs: &'a [Port],
    limit: usize,
    last: Option<SvTick>,
    poisoned: bool,
    replies: Vec<FrameV4>,
    written: Vec<bool>,
}

impl<'a, H: InProcDigitalHost> InProcBridge<'a, H> {
    pub fn new(host: H, inputs: &'a [Port], outputs: &'a [Port]) -> Result<Self> {
        let limit = batch_limit(inputs)?.min(batch_limit(outputs)?);
        Ok(Self {
            host,
            inputs,
            outputs,
            limit,
            last: None,
            poisoned: false,
            replies: Vec::with_capacity(limit),
            written: vec![false; outputs.len()],
        })
    }

    pub fn host(&self) -> &H {
        &self.host
    }

    pub fn is_poisoned(&self) -> bool {
        self.poisoned
    }

    pub fn run_tick(&mut self, sense: &FrameV4) -> Result<&FrameV4> {
        Ok(&self.run_batch(std::slice::from_ref(sense))?[0])
    }

    /// Borrow the entire reply batch until the next exchange. Like the V4
    /// codec, an empty flush submits nothing and leaves the stream usable.
    pub fn run_batch(&mut self, senses: &[FrameV4]) -> Result<&[FrameV4]> {
        if self.poisoned {
            return Err("binary stream poisoned, reset on a fresh stream".into());
        }
        if senses.is_empty() {
            return Err("empty batch".into());
        }
        self.poisoned = true;
        if senses.len() > self.limit {
            return Err("mixed or oversize batch".into());
        }

        // Check the whole envelope before allowing even one clock edge.
        let mut last = self.last;
        for (index, frame) in senses.iter().enumerate() {
            let FrameV4::Sense { tick, values } = frame else {
                return Err(if index == 0 {
                    "expected V4 Sense"
                } else {
                    "mixed or oversize batch"
                }
                .into());
            };
            if last.is_some_and(|t| *tick <= t.0) {
                if index == 0 {
                    return Err(format!("non-advancing V4 tick {tick}").into());
                }
                return Err("batch ticks must increase".into());
            }
            last = Some(SvTick(*tick));
            frame.validate(ProtocolCapabilities::FULL)?;
            check_ports(self.inputs, values)?;
        }

        while self.replies.len() < senses.len() {
            self.replies.push(FrameV4::Drive {
                tick: 0,
                values: self
                    .outputs
                    .iter()
                    .map(|p| p.zero())
                    .collect::<Result<_>>()?,
            });
        }
        for (frame, reply) in senses.iter().zip(&mut self.replies) {
            let FrameV4::Sense {
                tick,
                values: drives,
            } = frame
            else {
                unreachable!()
            };
            let FrameV4::Drive { tick: at, values } = reply else {
                unreachable!()
            };
            *at = *tick;
            InProcScratch {
                values,
                written: &mut self.written,
                error: None,
            }
            .settle(&mut self.host, SvTick(*tick), drives)?;
            check_ports(self.outputs, values)?;
            reply.validate(ProtocolCapabilities::FULL)?;
        }
        self.last = last;
        self.poisoned = false;
        Ok(&self.replies[..senses.len()])
    }
}

fn check_ports(ports: &[Port], values: &[PortValue]) -> Result<()> {
    if values.len() != ports.len() {
        return Err(format!("expected {} V4 ports, got {}", ports.len(), values.len()).into());
    }
    for (index, (&port, value)) in ports.iter().zip(values).enumerate() {
        if !port.accepts(value) {
            return Err(format!("V4 binding mismatch at port {index}, expected {port:?}").into());
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use bridge::{digest, BridgeV4, WireFormat};
    use std::{
        cell::RefCell,
        collections::VecDeque,
        io::{self, BufReader, Read, Write},
        rc::Rc,
        time::{Duration, Instant},
    };
    use wire_v4::LogicBit;
    use wire_v4_batch::BinaryFrameCodec;
    use zams_solve::{fnv1a, FNV_OFFSET};
    use PortValue::{Logic, Norton, Real};

    // Two in-memory pipes let both real BridgeV4 endpoints keep their codec
    // state across batches, without threads or OS-specific pipe capacities.
    #[derive(Clone, Default)]
    struct Pipe(Rc<RefCell<VecDeque<u8>>>);

    impl Read for Pipe {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            self.0.borrow_mut().read(buf)
        }
    }

    impl Write for Pipe {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.0.borrow_mut().write(bytes)
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    type Endpoint = BridgeV4<BufReader<Pipe>, Pipe>;

    struct Wire {
        host: Endpoint,
        runner: Endpoint,
        format: WireFormat,
        senses: Vec<FrameV4>,
        drives: Vec<FrameV4>,
    }

    impl Wire {
        fn new(offer: &str, format: WireFormat) -> Result<Self> {
            let mut requests = Pipe::default();
            let replies = Pipe::default();
            // Both constructors block on the handshake. Preload the ACK
            // and then verify the host emitted exactly those bytes.
            let ack = format!("{}\n", digest(offer));
            requests.write_all(ack.as_bytes())?;
            let input = BufReader::new(requests.clone());
            let runner = match format {
                WireFormat::Hex => BridgeV4::accept(input, replies.clone(), offer)?,
                WireFormat::BinaryBatch => {
                    BridgeV4::accept_with_format(input, replies.clone(), offer, format)?
                }
            };
            let input = BufReader::new(replies);
            let host = match format {
                WireFormat::Hex => BridgeV4::connect(input, requests.clone(), offer)?,
                WireFormat::BinaryBatch => {
                    BridgeV4::connect_with_format(input, requests.clone(), offer, format)?
                }
            };
            assert_eq!(requests.0.take(), ack.as_bytes());
            assert_eq!(host.capabilities(), runner.capabilities());
            Ok(Self {
                host,
                runner,
                format,
                senses: Vec::new(),
                drives: Vec::new(),
            })
        }

        fn exchange(
            &mut self,
            batch: &[FrameV4],
            mut respond: impl FnMut(&FrameV4, &mut Endpoint) -> Result<()>,
        ) -> Result<()> {
            self.senses.clear();
            self.drives.clear();
            if self.format == WireFormat::BinaryBatch {
                self.host.send_batch(batch)?;
            }
            for frame in batch {
                // Hex uses FrameV4::write_line/read_line in each direction.
                if self.format == WireFormat::Hex {
                    self.host.send(frame)?;
                }
                let sense = self.runner.receive()?.ok_or("missing Sense")?;
                respond(&sense, &mut self.runner)?;
                self.senses.push(sense);
                if self.format == WireFormat::Hex {
                    self.drives
                        .push(self.host.receive()?.ok_or("missing Drive")?);
                }
            }
            // BridgeV4::send stages a binary reply until the final tick.
            if self.format == WireFormat::BinaryBatch {
                for _ in batch {
                    self.drives
                        .push(self.host.receive()?.ok_or("missing Drive")?);
                }
            }
            Ok(())
        }

        // Compare both decoded directions outside the timed exchange. The
        // canonical bytes include every IEEE sign bit and both logic planes.
        fn check(&self, senses: &[FrameV4], drives: &[FrameV4]) -> Result<()> {
            for (wire, direct) in [(&self.senses, senses), (&self.drives, drives)] {
                assert_eq!(wire.len(), direct.len());
                for (a, b) in wire.iter().zip(direct) {
                    assert_eq!(a.encode()?, b.encode()?);
                }
            }
            Ok(())
        }
    }

    fn sense(tick: u64, values: Vec<PortValue>) -> FrameV4 {
        FrameV4::Sense { tick, values }
    }

    fn bit(high: bool) -> PortValue {
        logic_value(1, vec![high.into()], vec![0]).unwrap()
    }

    #[derive(Default)]
    struct Echo {
        calls: u32,
        settle_at: u32,
    }

    impl InProcDigitalHost for Echo {
        fn step(
            &mut self,
            _: SvTick,
            delta: u32,
            drives: &[DriveSignal],
            reply: &mut InProcScratch<'_>,
        ) -> Result<Delta> {
            self.calls += 1;
            if delta < self.settle_at {
                return Ok(Delta::Again);
            }
            // Deliberately produce ports in reverse layout order.
            for (slot, value) in drives.iter().enumerate().rev() {
                reply.write(slot, value.clone())?;
            }
            Ok(Delta::Settled)
        }
    }

    #[test]
    fn four_state_planes_and_ieee_words_match_binary_and_text() -> Result<()> {
        let cap = f64::from_bits(1);
        let specs = |prefix| {
            [
                format!("{prefix}:real"),
                format!("{prefix}bus:65"),
                format!(
                    "{prefix}u,{prefix}d,{prefix}g,{prefix}i,{prefix}c:ee={:016x}",
                    cap.to_bits()
                ),
            ]
        };
        let offer = layout::offer(1, false, &specs("a"), &specs("b"));
        let (inputs, outputs) = Port::from_layout(&offer)?;
        let mut digital = InProcBridge::new(Echo::default(), &inputs, &outputs)?;
        let batch = [
            (0, -0.),
            (1, 0.),
            (1 << 53, cap),
            (u64::MAX - 1, f64::MIN),
            (u64::MAX, f64::MAX),
        ]
        .map(|(tick, x)| {
            sense(
                tick,
                vec![
                    Real(x),
                    Logic(LogicVector::new(65, vec![10, 1], vec![12, 1]).unwrap()),
                    Norton(NortonNet {
                        up: -0.,
                        down: f64::MIN_POSITIVE,
                        g_eq: 0.1,
                        i_eq: x,
                        cap,
                    }),
                ],
            )
        });
        let replies = batch
            .iter()
            .map(|frame| digital.run_tick(frame).cloned())
            .collect::<Result<Vec<_>>>()?;
        for format in [WireFormat::BinaryBatch, WireFormat::Hex] {
            let mut wire = Wire::new(&offer, format)?;
            wire.exchange(&batch, |frame, runner| {
                let FrameV4::Sense { tick, values } = frame else {
                    panic!("expected Sense")
                };
                runner.send(&FrameV4::Drive {
                    tick: *tick,
                    values: values.clone(),
                })
            })?;
            wire.check(&batch, &replies)?;
            for (reply, zero) in wire.drives.iter().zip([-0.0_f64, 0.0]) {
                let FrameV4::Drive { values, .. } = reply else {
                    unreachable!()
                };
                let [Real(x), Logic(_), Norton(net)] = values.as_slice() else {
                    unreachable!()
                };
                assert_eq!(x.to_bits(), zero.to_bits());
                assert_eq!(net.i_eq.to_bits(), zero.to_bits());
                assert_eq!(net.up.to_bits(), (-0.0_f64).to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn negotiated_layout_distinguishes_norton_and_zero_capacitance_ee() -> Result<()> {
        let offer = layout::offer_with_islands(
            1,
            true,
            &["a:65".into(), "ref:real".into()],
            &[
                "g,i:norton_net".into(),
                "u,d,y,j,c:ee=0000000000000000".into(),
            ],
            true,
        );
        let (inputs, outputs) = Port::from_layout(&offer)?;
        assert_eq!(inputs, [Port::Logic(65), Port::Real]);
        assert_eq!(outputs, [Port::Norton, Port::Ee(0)]);
        assert!(Port::Norton.accepts(&Norton(NortonNet::OPEN)));
        for net in [
            NortonNet {
                up: -0.,
                ..NortonNet::OPEN
            },
            NortonNet {
                down: -0.,
                ..NortonNet::OPEN
            },
            NortonNet {
                cap: -0.,
                ..NortonNet::OPEN
            },
        ] {
            assert!(!Port::Norton.accepts(&Norton(net)));
            assert_eq!(Port::Ee(0).accepts(&Norton(net)), net.cap.to_bits() == 0);
        }
        for invalid in [
            offer.replace(":L:65:", ":L:0:"),
            offer.replace(":R:64:", ":R:32:"),
            offer.replace(
                "g,i:O:N:320:0000000000000000",
                "g,i:O:N:320:0000000000000001",
            ),
            offer.replace(
                "j,c:O:N:320:0000000000000000",
                "j,c:O:N:320:7ff0000000000000",
            ),
        ] {
            assert!(Port::from_layout(&invalid).is_err());
        }
        Ok(())
    }

    #[test]
    fn byte_limited_batch_matches_binary_codec_at_extended_count() -> Result<()> {
        // 255 ports require the four-byte count. With a one-byte count
        // the 122nd tick would still fit. The last logic word is partial.
        let mut ports = vec![Port::Logic(17_042 * 64 - 1), Port::Norton, Port::Ee(1)];
        ports.resize(255, Port::Real);
        let limit = batch_limit(&ports)?;
        assert_eq!(limit, 121);
        assert!(limit < MAX_BATCH);
        let values = ports.iter().map(|p| p.zero()).collect::<Result<Vec<_>>>()?;
        let mut codec = BinaryFrameCodec::default();
        // Subtract two real encodings to isolate one tick, without assuming
        // any header or CRC size. Exercise both sides of the count switch.
        for n in [254, 255] {
            let pair = [0, 1].map(|t| sense(t, values[..n].to_vec()));
            let mut out = Vec::new();
            codec.encode_batch_into(&pair[..1], &mut out)?;
            let single = out.len();
            out.clear();
            codec.encode_batch_into(&pair, &mut out)?;
            assert_eq!(tick_bytes(&ports[..n])?, out.len() - single);
        }
        let frames: Vec<_> = (0..=limit)
            .map(|t| sense(t as u64, values.clone()))
            .collect();
        codec.encode_batch_into(&frames[..limit], &mut io::sink())?;
        assert!(codec.encode_batch_into(&frames, &mut io::sink()).is_err());
        assert!(codec.is_poisoned());
        drop(codec);

        let bridge = || InProcBridge::new(Echo::default(), &ports, &ports);
        let mut direct = bridge()?;
        assert_eq!(direct.run_batch(&frames[..limit])?.len(), limit);
        assert_eq!(direct.host().calls as usize, limit);
        let mut fresh = bridge()?;
        assert!(fresh.run_batch(&frames).is_err());
        assert!(fresh.is_poisoned());
        assert_eq!(fresh.host().calls, 0);
        Ok(())
    }

    #[test]
    fn validation_and_poison_match_v4_without_partial_delivery() -> Result<()> {
        let good = || sense(1, vec![Real(0.)]);
        let mut cases = vec![
            vec![],
            vec![good(), sense(1, vec![Real(1.)])],
            vec![good(), sense(0, vec![Real(1.)])],
            vec![
                good(),
                FrameV4::Drive {
                    tick: 2,
                    values: vec![Real(1.)],
                },
            ],
            (0..=MAX_BATCH as u64)
                .map(|t| sense(t, vec![Real(0.)]))
                .collect(),
        ];
        for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            cases.push(vec![good(), sense(2, vec![Real(invalid)])]);
        }
        let offer = layout::offer(1, false, &["cmp:real".into()], &["y:real".into()]);
        // runner-core::digest of this exact ASCII offer, excluding LF.
        const DIGEST: &str = "cd71c17edf7eae038ab6195f918837c6fe65d07095e7752441d876b901e8a457";
        assert_eq!(digest(&offer), DIGEST);
        let ack = format!("{DIGEST}\n");
        for batch in cases {
            let mut wire = BridgeV4::accept_with_format(
                ack.as_bytes(),
                Vec::new(),
                &offer,
                WireFormat::BinaryBatch,
            )?;
            let mut direct = InProcBridge::new(Echo::default(), &[Port::Real], &[Port::Real])?;
            let expected = wire.send_batch(&batch).unwrap_err().to_string();
            assert_eq!(direct.run_batch(&batch).unwrap_err().to_string(), expected);
            assert_eq!(direct.host().calls, 0);
            let retry = wire.send_batch(&[good()]);
            assert_eq!(direct.is_poisoned(), retry.is_err());
            assert_eq!(direct.run_tick(&good()).is_err(), retry.is_err());
        }
        Ok(())
    }

    #[test]
    fn borrows_original_sense_slices_and_propagates_host_errors() -> Result<()> {
        struct Probe<'a>(&'a [FrameV4]);
        impl InProcDigitalHost for Probe<'_> {
            fn step(
                &mut self,
                tick: SvTick,
                _: u32,
                drives: &[DriveSignal],
                out: &mut InProcScratch<'_>,
            ) -> Result<Delta> {
                let FrameV4::Sense { values, .. } = &self.0[tick.0 as usize] else {
                    unreachable!()
                };
                assert!(std::ptr::eq(values.as_slice(), drives));
                out.write(0, Real(0.))?;
                if tick.0 == MAX_BATCH as u64 + 1 {
                    return Err("RTL commit failed".into());
                }
                Ok(Delta::Settled)
            }
        }
        let frames: Vec<_> = (0..MAX_BATCH + 2)
            .map(|t| sense(t as u64, vec![bit(t % 2 == 0)]))
            .collect();
        let mut host = InProcBridge::new(Probe(&frames), &[Port::Logic(1)], &[Port::Real])?;
        assert_eq!(host.run_batch(&frames[..MAX_BATCH])?.len(), MAX_BATCH);
        let err = host.run_batch(&frames[MAX_BATCH..]).unwrap_err();
        assert_eq!(err.to_string(), "RTL commit failed");
        assert!(host.is_poisoned());
        Ok(())
    }

    #[test]
    fn ignored_bad_writes_and_early_publication_are_terminal() -> Result<()> {
        struct Fault(usize);
        impl InProcDigitalHost for Fault {
            fn step(
                &mut self,
                _: SvTick,
                _: u32,
                _: &[DriveSignal],
                out: &mut InProcScratch<'_>,
            ) -> Result<Delta> {
                out.write(0, Real(0.))?;
                if self.0 == 2 {
                    return Ok(Delta::Again);
                }
                let _ = out.write(self.0, Real(1.));
                Ok(Delta::Settled)
            }
        }
        for (i, reason) in ["duplicate", "unknown", "before settlement"]
            .iter()
            .enumerate()
        {
            let mut host = InProcBridge::new(Fault(i), &[], &[Port::Real])?;
            let err = host.run_tick(&sense(0, vec![])).unwrap_err();
            assert!(err.to_string().contains(reason));
            assert!(host.is_poisoned());
        }
        Ok(())
    }

    #[test]
    fn layout_time_and_delta_guards_fail_closed() -> Result<()> {
        for bad in [
            sense(2, vec![]),
            sense(2, vec![bit(true), bit(false)]),
            sense(2, vec![Real(1.)]),
            sense(2, vec![Logic(LogicVector::new(2, vec![1], vec![0])?)]),
            FrameV4::Drive {
                tick: 2,
                values: vec![bit(true)],
            },
        ] {
            let mut host =
                InProcBridge::new(Echo::default(), &[Port::Logic(1)], &[Port::Logic(1)])?;
            assert!(host.run_batch(&[sense(1, vec![bit(true)]), bad]).is_err());
            assert_eq!(host.host().calls, 0);
            assert!(host.is_poisoned());
        }
        for outputs in [&[][..], &[Port::Real, Port::Real], &[Port::Logic(1)]] {
            let mut host = InProcBridge::new(Echo::default(), &[Port::Real], outputs)?;
            assert!(host.run_tick(&sense(0, vec![Real(0.)])).is_err());
            assert!(host.is_poisoned());
        }
        for settle_at in [MAX_DELTAS - 1, MAX_DELTAS] {
            let mut host = InProcBridge::new(
                Echo {
                    calls: 0,
                    settle_at,
                },
                &[],
                &[],
            )?;
            let frame = sense(5, vec![]);
            let settled = host.run_tick(&frame);
            if settle_at == MAX_DELTAS {
                assert!(settled.unwrap_err().to_string().contains("COSIM-OSC"));
            } else {
                settled?;
                assert!(host.run_tick(&frame).is_err());
            }
            assert_eq!(host.host().calls, MAX_DELTAS);
            assert!(host.is_poisoned());
            assert!(host.run_tick(&sense(6, vec![])).is_err());
        }
        Ok(())
    }

    #[test]
    fn failed_drive_discards_staged_batch_and_poison_matches_runner() -> Result<()> {
        struct BadDrive(f64);
        impl InProcDigitalHost for BadDrive {
            fn step(
                &mut self,
                tick: SvTick,
                _: u32,
                _: &[DriveSignal],
                out: &mut InProcScratch<'_>,
            ) -> Result<Delta> {
                out.write(0, Real(if tick.0 == 0 { 0. } else { self.0 }))?;
                Ok(Delta::Settled)
            }
        }
        let batch = [sense(0, vec![]), sense(1, vec![])];
        for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            let mut host = InProcBridge::new(BadDrive(bad), &[], &[Port::Real])?;
            let mut wire = BinaryFrameCodec::default();
            let drive = |tick, x| FrameV4::Drive {
                tick,
                values: vec![Real(x)],
            };
            let mut bytes = vec![];
            let error = wire
                .encode_batch_into(&[drive(0, 0.), drive(1, bad)], &mut bytes)
                .unwrap_err();
            assert_eq!(
                host.run_batch(&batch).unwrap_err().to_string(),
                error.to_string()
            );
            assert!(bytes.is_empty());
            assert!(wire.is_poisoned() && host.is_poisoned());
            assert!(wire.flush_batch(&mut bytes).is_err());
            assert!(host.run_tick(&sense(2, vec![])).is_err());
        }
        Ok(())
    }

    // 32 time-interleaved SARs. Each batch visits every lane once. Feedback
    // from that lane's DAC is due on its next visit, never inside this batch.
    const LANES: usize = 32;
    const BITS: usize = 12;
    const MID: u16 = 1 << (BITS - 1);
    // Include the warmup and the next calibration update on the text path.
    const TEXT_SAMPLES: usize = 17;

    #[allow(clippy::manual_is_multiple_of)] // Keep the fixture usable before Rust 1.87.
    fn calibration(sample: usize) -> bool {
        sample % 16 == 0
    }

    #[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
    struct Lane {
        code: u16,
        trim: i16,
    }

    // Independent single-step runner model. Only decoded Sense values feed
    // its registers. Reuse one Drive and swap the pins that change level.
    struct WireSar {
        wire: Wire,
        lanes: [Lane; LANES],
        drive: FrameV4,
        spare: [PortValue; BITS],
    }

    impl WireSar {
        fn new(offer: &str, format: WireFormat) -> Result<Self> {
            let mut values = vec![bit(false); BITS];
            values.push(Norton(NortonNet::OPEN));
            Ok(Self {
                wire: Wire::new(offer, format)?,
                lanes: [Lane::default(); LANES],
                drive: FrameV4::Drive { tick: 0, values },
                spare: std::array::from_fn(|_| bit(true)),
            })
        }

        fn exchange(&mut self, batch: &[FrameV4]) -> Result<()> {
            self.wire.exchange(batch, |sense, runner| {
                let FrameV4::Sense { tick, values } = sense else {
                    panic!("expected Sense")
                };
                let [Logic(cmp), Real(vref)] = values.as_slice() else {
                    panic!("invalid SAR inputs")
                };
                let cycle = *tick as usize / LANES;
                let lane = &mut self.lanes[*tick as usize % LANES];
                let weight = MID >> (cycle % BITS);
                if weight == MID {
                    lane.code = 0;
                }
                if cmp.bit(0) == Some(LogicBit::One) {
                    lane.code += weight;
                }
                let trial = if weight == 1 {
                    if calibration(cycle / BITS) {
                        lane.trim += (lane.code as i16 - MID as i16).signum();
                    }
                    MID
                } else {
                    lane.code + weight / 2
                };
                let FrameV4::Drive { tick: at, values } = &mut self.drive else {
                    unreachable!()
                };
                *at = *tick;
                for (i, pin) in values[..BITS].iter_mut().enumerate() {
                    if level(pin) != usize::from((trial >> i) & 1) {
                        std::mem::swap(pin, &mut self.spare[i]);
                    }
                }
                values[BITS] = Norton(NortonNet {
                    g_eq: 1. / 1024.,
                    i_eq: f64::from(lane.trim) * vref / (4096. * 1024.),
                    ..NortonNet::OPEN
                });
                runner.send(&self.drive)
            })
        }
    }

    struct Sar {
        lanes: [Lane; LANES],
        // LogicVector owns immutable planes. Rotate a fixed pool of single-bit
        // vectors through the output slots, which all start at logic zero.
        // Each level has LANES * BITS + 1 vectors across pool and slots.
        // Even when every slot has one level, pop has a spare and returning
        // the old pin with push cannot exceed that level's initial capacity.
        levels: [Vec<PortValue>; 2],
    }

    impl Default for Sar {
        fn default() -> Self {
            let count = LANES * BITS + 1;
            let mut low = Vec::with_capacity(count);
            low.push(bit(false));
            let high = (0..count).map(|_| bit(true)).collect();
            Self {
                lanes: [Lane::default(); LANES],
                levels: [low, high],
            }
        }
    }

    fn level(value: &PortValue) -> usize {
        let Logic(bits) = value else {
            panic!("expected logic")
        };
        match bits.bit(0) {
            Some(LogicBit::Zero) => 0,
            Some(LogicBit::One) => 1,
            _ => panic!("unknown SAR bit"),
        }
    }

    impl InProcDigitalHost for Sar {
        fn step(
            &mut self,
            tick: SvTick,
            delta: u32,
            drives: &[DriveSignal],
            reply: &mut InProcScratch<'_>,
        ) -> Result<Delta> {
            let [cmp, Real(vref)] = drives else {
                return Err("invalid SAR inputs".into());
            };
            let cycle = tick.0 as usize / LANES;
            let shift = BITS - 1 - cycle % BITS;
            let lane = &mut self.lanes[tick.0 as usize % LANES];
            if delta == 0 {
                if shift == BITS - 1 {
                    lane.code = 0;
                }
                lane.code |= (level(cmp) as u16) << shift;
                // Every sixteenth conversion measures a known midscale input.
                // Servo the trim DAC one LSB toward cancellation of the offset.
                if shift == 0 && calibration(cycle / BITS) {
                    lane.trim += (lane.code as i16 - MID as i16).signum();
                }
                return Ok(Delta::Again);
            }

            let trial = if shift == 0 {
                MID
            } else {
                lane.code | (1 << (shift - 1))
            };
            for pin in 0..BITS {
                let b = usize::from((trial >> pin) & 1);
                let old = reply.write(pin, self.levels[b].pop().unwrap())?;
                self.levels[level(&old)].push(old);
            }
            let g_eq = 1. / 1024.;
            let i_eq = f64::from(lane.trim) * (vref / 4096.) * g_eq;
            reply.write(
                BITS,
                Norton(NortonNet {
                    g_eq,
                    i_eq,
                    ..NortonNet::OPEN
                }),
            )?;
            Ok(Delta::Settled)
        }
    }

    // All dynamic storage used by the direct path must stay put after warmup.
    fn allocation<T>(v: &Vec<T>) -> (*const T, usize) {
        (v.as_ptr(), v.capacity())
    }

    fn scratch_storage(
        direct: &InProcBridge<'_, Sar>,
        batch: &[FrameV4; LANES],
        spare: &[PortValue; LANES],
    ) -> impl Eq + std::fmt::Debug + Copy {
        fn list(frame: &FrameV4) -> &Vec<PortValue> {
            match frame {
                FrameV4::Sense { values, .. } | FrameV4::Drive { values, .. } => values,
                _ => unreachable!(),
            }
        }
        let lists = std::array::from_fn::<_, LANES, _>(|i| {
            [
                allocation(list(&batch[i])),
                allocation(list(&direct.replies[i])),
            ]
        });
        // The plane pairs move between slots, spares and level pools. Check
        // the complete inventory, independent of order, with stack scratch.
        let mut logic = batch
            .iter()
            .chain(&direct.replies)
            .flat_map(list)
            .chain(spare)
            .chain(direct.host.levels.iter().flatten())
            .filter_map(|v| match v {
                Logic(bits) => Some(plane_storage(bits)),
                _ => None,
            });
        const PAIRS: usize = 2 * LANES + 2 * (LANES * BITS + 1);
        let mut planes = std::array::from_fn::<_, PAIRS, _>(|_| logic.next().unwrap());
        assert!(logic.next().is_none());
        planes.sort_unstable();
        (
            allocation(&direct.replies),
            allocation(&direct.written),
            direct.host.levels.each_ref().map(allocation),
            lists,
            planes,
        )
    }

    #[derive(Debug, PartialEq, Eq)]
    struct Trace {
        hash: u64,
        events: usize,
        digital: [Lane; LANES],
        capacitor_bits: [u64; LANES],
    }

    fn k6(compare_wire: bool) -> Result<Trace> {
        let mut pins: Vec<_> = (0..BITS).map(|p| format!("dac{p}:1")).collect();
        pins.push("g,i:norton_net".into());
        let offer = layout::offer(1, false, &["cmp:1".into(), "vref:real".into()], &pins);
        let (inputs, outputs) = Port::from_layout(&offer)?;
        let mut direct = InProcBridge::new(Sar::default(), &inputs, &outputs)?;
        let mut peers = if compare_wire {
            Some((
                WireSar::new(&offer, WireFormat::BinaryBatch)?,
                WireSar::new(&offer, WireFormat::Hex)?,
            ))
        } else {
            None
        };
        let mut batch =
            std::array::from_fn::<_, LANES, _>(|_| sense(0, vec![bit(false), Real(0.)]));
        let mut spare = std::array::from_fn::<_, LANES, _>(|_| bit(true));
        let mut trial = [MID; LANES];
        let mut trim = [0.; LANES];
        let mut capacitor = [0.; LANES];
        let mut storage = None;
        let mut hash = FNV_OFFSET;
        let mut events = 0;
        let mut direct_time = Duration::ZERO;
        let mut binary_time = Duration::ZERO;

        // Warm both transports for one full conversion. Count one digital
        // event per completed comparison, not per pin or delta.
        for cycle in 0..321 * BITS {
            let sample = cycle / BITS;
            let vref = 1.2 + (sample % 7) as f64 * 0.0001;
            let lsb = vref / 4096.;
            let offset = |lane: usize| (lane % 15) as i16 - 7;
            let signal = |lane: usize| {
                if calibration(sample) {
                    MID
                } else {
                    ((317 * sample + 103 * lane) % 4096) as u16
                }
            };
            for (lane, frame) in batch.iter_mut().enumerate() {
                let FrameV4::Sense { tick, values } = frame else {
                    unreachable!()
                };
                *tick = (cycle * LANES + lane) as u64;
                let held = (f64::from(signal(lane)) + 0.5) * lsb;
                let target = f64::from(trial[lane]) * lsb + trim[lane];
                // First-order settling leaves 1/16384 of the preceding error.
                capacitor[lane] = target + (capacitor[lane] - target) / 16384.;
                let cmp = held + f64::from(offset(lane)) * lsb >= capacitor[lane];
                if level(&values[0]) != usize::from(cmp) {
                    std::mem::swap(&mut values[0], &mut spare[lane]);
                }
                values[1] = Real(vref);
            }

            let start = Instant::now();
            let replies = direct.run_batch(&batch)?;
            let elapsed = start.elapsed();
            if sample != 0 {
                direct_time += elapsed;
                events += replies.len();
            }
            if let Some((binary, text)) = &mut peers {
                let start = Instant::now();
                binary.exchange(&batch)?;
                if sample != 0 {
                    binary_time += start.elapsed();
                }
                binary.wire.check(&batch, replies)?;
                if sample < TEXT_SAMPLES {
                    text.exchange(&batch)?;
                    text.wire.check(&batch, replies)?;
                    assert_eq!(text.lanes, binary.lanes);
                }
            }

            for (lane, reply) in replies.iter().enumerate() {
                let FrameV4::Drive { tick, values } = reply else {
                    unreachable!()
                };
                assert_eq!(*tick, (cycle * LANES + lane) as u64);
                trial[lane] = values[..BITS]
                    .iter()
                    .enumerate()
                    .fold(0, |code, (i, pin)| code | ((level(pin) as u16) << i));
                let Norton(net) = values[BITS] else {
                    panic!("missing trim DAC")
                };
                trim[lane] = net.i_eq / net.g_eq;
                let FrameV4::Sense { values, .. } = &batch[lane] else {
                    unreachable!()
                };
                hash = fnv1a(hash, &tick.to_le_bytes());
                hash = fnv1a(hash, &[level(&values[0]) as u8]);
                hash = fnv1a(hash, &trial[lane].to_le_bytes());
                for word in [
                    vref,
                    capacitor[lane],
                    net.up,
                    net.down,
                    net.g_eq,
                    net.i_eq,
                    net.cap,
                ] {
                    hash = fnv1a(hash, &word.to_le_bytes());
                }
            }
            let now = scratch_storage(&direct, &batch, &spare);
            assert_eq!(*storage.get_or_insert(now), now);
            if let Some((binary, _)) = &peers {
                assert_eq!(direct.host().lanes, binary.lanes);
            }
            if sample >= 128 && cycle % BITS == BITS - 1 {
                for (lane, state) in direct.host().lanes.iter().enumerate() {
                    assert_eq!(state.trim, offset(lane));
                    assert_eq!(state.code, signal(lane));
                }
            }
        }
        assert_eq!(events, 122_880);
        if compare_wire {
            let rate = |duration: Duration| events as f64 / duration.as_secs_f64();
            eprintln!(
                "K6 {events} measured events, batch={LANES}, BridgeV4 parity (including warmup) binary {} ticks, text first {} ticks, inproc {:.2} events/sec ({} ns), binary in memory {:.2} events/sec ({} ns), speedup {:.3}x, trace {hash:016x}",
                events + BITS * LANES, TEXT_SAMPLES * BITS * LANES,
                rate(direct_time), direct_time.as_nanos(), rate(binary_time), binary_time.as_nanos(),
                binary_time.as_secs_f64() / direct_time.as_secs_f64()
            );
        }
        Ok(Trace {
            hash,
            events,
            digital: direct.host().lanes,
            capacitor_bits: capacitor.map(f64::to_bits),
        })
    }

    #[test]
    fn k6_calibrated_sar_transport_parity_and_repeatability() -> Result<()> {
        // Scalar reference, including the first (warmup) conversion. The
        // last conversion is midscale, with offsets repeating every 15 lanes.
        const CAPACITOR_BITS: [u64; LANES] = [
            0x3fe326d796eacbd1,
            0x3fe3293e3eda6983,
            0x3fe32ba4e6ca0735,
            0x3fe32e0b8eb9a4e7,
            0x3fe3307236a94299,
            0x3fe332d8de98e04c,
            0x3fe3353f86887dfe,
            0x3fe337a62e781bb0,
            0x3fe33a0cd667b962,
            0x3fe33c737e575714,
            0x3fe33eda2646f4c7,
            0x3fe34140ce369279,
            0x3fe343a77626302b,
            0x3fe3460e1e15cddd,
            0x3fe34874c6056b8f,
            0x3fe326d796eacbd1,
            0x3fe3293e3eda6983,
            0x3fe32ba4e6ca0735,
            0x3fe32e0b8eb9a4e7,
            0x3fe3307236a94299,
            0x3fe332d8de98e04c,
            0x3fe3353f86887dfe,
            0x3fe337a62e781bb0,
            0x3fe33a0cd667b962,
            0x3fe33c737e575714,
            0x3fe33eda2646f4c7,
            0x3fe34140ce369279,
            0x3fe343a77626302b,
            0x3fe3460e1e15cddd,
            0x3fe34874c6056b8f,
            0x3fe326d796eacbd1,
            0x3fe3293e3eda6983,
        ];
        let trace = k6(true)?;
        assert_eq!(trace.hash, 0x601adab2f884173a);
        assert_eq!(trace.capacitor_bits, CAPACITOR_BITS);
        assert_eq!(trace, k6(false)?);
        Ok(())
    }
}
