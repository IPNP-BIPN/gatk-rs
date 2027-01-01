//! `--debug-assembly-variants-out`, ported from `ReadThreadingAssembler.addAssembledVariantsToEventMapOutput`
//! and the writer HaplotypeCaller's and Mutect2's engines open for it (GATK 4.6.2.0).
//!
//! Every assembled event of every region, before trimming, as a sites-only record, goes into a
//! `PriorityQueue` ordered by contig and start. Once the queue holds 300, each new event first
//! writes the queue's first 200 **in its array order** and removes none of them, so they are
//! written again later; at shutdown the whole queue is written, again in array order. A heap's
//! array is sorted only while events arrive in order, which the regions mostly do.

use std::cmp::Ordering;

use gatk_engine::priority_queue::PriorityQueue;
use htsjdk_vcf::variant::{Value, VariantContext};

/// The queue and what has been written ahead of it.
#[derive(Debug, Clone)]
pub struct AssemblyVariantsOut {
    /// The contigs in dictionary order, for `VariantContextComparator`.
    contigs: Vec<String>,
    /// Each event with its contig's index in `contigs`, looked up once when it is queued.
    queue: PriorityQueue<Queued, fn(&Queued, &Queued) -> Ordering>,
    written: Vec<VariantContext>,
}

type Queued = (Option<usize>, VariantContext);

/// `VariantContextComparator`: the contig's index, then the start.
fn compare(a: &Queued, b: &Queued) -> Ordering {
    a.0.cmp(&b.0).then(a.1.start.cmp(&b.1.start))
}

impl AssemblyVariantsOut {
    pub fn new(contigs: Vec<String>) -> AssemblyVariantsOut {
        AssemblyVariantsOut {
            contigs,
            queue: PriorityQueue::new(compare),
            written: Vec::new(),
        }
    }

    /// `queue.add(event.convertToVariantContext("assembly"))`, after the early write.
    pub fn add_event(&mut self, event: &gatk_engine::event_map::Event) {
        if self.queue.len() >= 300 {
            let first = self.queue.iter().take(200).map(|(_, vc)| vc.clone());
            self.written.extend(first);
        }
        let mut vc = VariantContext::new(
            event.contig(),
            i64::from(event.start()),
            vec![event.ref_allele().clone(), event.alt_allele().clone()],
        );
        vc.stop = i64::from(event.end());
        if event.is_collapsed() {
            vc.attributes
                .push(("XC".to_string(), Value::Str("1".to_string())));
        }
        let index = self.contigs.iter().position(|c| *c == vc.contig);
        // `PriorityQueue.offer`, through the shared heap in `gatk_engine::priority_queue`.
        self.queue.push((index, vc));
    }

    /// What was written before any shutdown: on Spark, where there is none, all of it.
    pub fn written(&self) -> &[VariantContext] {
        &self.written
    }

    /// What the file holds at shutdown: the early writes, then the queue in its array order.
    pub fn records(&self) -> Vec<VariantContext> {
        let mut out = self.written.clone();
        out.extend(self.queue.iter().map(|(_, vc)| vc.clone()));
        out
    }
}
