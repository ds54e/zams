use crate::*;

#[test]
fn only_the_current_active_token_can_cancel_a_producer() {
    let mut h = CancelTimerHeap::new();
    let stale = h.arm(2, 0, PhysTime(1));
    let current = h.arm(2, 0, PhysTime(4));
    assert_ne!(stale, current);
    assert!(!h.cancel(2, stale));
    assert!(!h.cancel(1, current));
    assert_eq!(h.peek_earliest().unwrap().token, current);
    assert!(h.cancel(2, current));
    assert!(!h.cancel(2, current));
    assert!(h.is_empty());
    let later = h.arm(2, 0, PhysTime(5));
    assert!(!h.cancel(2, current));
    assert_eq!(h.pop_earliest().unwrap().token, later);
    assert!(!h.cancel(2, later));
    assert_eq!(h.pop_earliest(), None);
}

#[test]
fn generation_floor_and_producer_cancellation_filter_due_batches() {
    let mut h = CancelTimerHeap::new();
    let retired = h.arm(1, 1, PhysTime(0));
    h.arm(3, 4, PhysTime(3));
    h.arm(8, 3, PhysTime(2));
    h.arm(2, 2, PhysTime(2));
    h.arm(4, 3, PhysTime(1));
    h.cancel_producer(4);
    h.invalidate_below_generation(2);
    h.invalidate_below_generation(0);
    assert!(!h.cancel(1, retired));
    h.arm(5, 1, PhysTime(1));
    assert!(h.pop_all_at(PhysTime(1)).is_empty());
    assert_eq!(
        h.pop_all_at(PhysTime(2))
            .iter()
            .map(|e| e.producer)
            .collect::<Vec<_>>(),
        [2, 8]
    );
    assert_eq!(h.peek_earliest().unwrap().at, PhysTime(3));
    assert_eq!(h.pop_earliest().unwrap().producer, 3);
    assert!(h.is_empty());
}

#[test]
fn popping_a_later_batch_keeps_earlier_tokens_live() {
    let mut h = CancelTimerHeap::new();
    let first = h.arm(1, 0, PhysTime(1));
    h.arm(2, 0, PhysTime(2));
    assert_eq!(h.pop_all_at(PhysTime(2))[0].producer, 2);
    assert!(h.cancel(1, first));
    assert!(h.is_empty());
}
