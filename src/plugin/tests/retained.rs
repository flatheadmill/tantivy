use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Arc;

use super::{MarkerPlugin, MARKER};
use crate::directory::error::OpenReadError;
use crate::directory::{Directory, RamDirectory, META_LOCK};
use crate::index::SegmentComponent;
use crate::plugin::*;
use crate::schema::{Schema, STORED, TEXT};
use crate::{Index, IndexWriter, ReloadPolicy, SegmentReader, TantivyDocument, TantivyError};

#[derive(Default)]
struct RetainedMarker {
    directory: RamDirectory,
    locked_captures: AtomicUsize,
    finishes: Arc<AtomicUsize>,
    fail: Arc<AtomicBool>,
}

impl SegmentPlugin for RetainedMarker {
    fn extensions(&self) -> &[&str] {
        &["marker", "optional"]
    }

    fn create_writer(&self, ctx: &PluginWriterContext) -> crate::Result<Box<dyn PluginWriter>> {
        MarkerPlugin.create_writer(ctx)
    }

    fn merge(&self, ctx: PluginMergeContext) -> crate::Result<()> {
        MarkerPlugin.merge(ctx)
    }

    fn capture_reader(
        &self,
        ctx: &mut PluginReaderContext<'_>,
    ) -> crate::Result<Option<PendingPluginReader>> {
        // RamDirectory holds a lock exactly while its lock file exists.
        if self.directory.exists(&META_LOCK.filepath)? {
            self.locked_captures.fetch_add(1, Ordering::SeqCst);
        }
        assert!(matches!(
            ctx.open_read("store"),
            Err(TantivyError::InvalidArgument(_))
        ));
        assert!(matches!(
            ctx.open_read("optional"),
            Err(TantivyError::OpenReadError(
                OpenReadError::FileDoesNotExist(_)
            ))
        ));
        let file = ctx.open_read("marker")?;
        let directory = self.directory.clone();
        let finishes = self.finishes.clone();
        let fail = self.fail.clone();
        Ok(Some(Box::new(move || {
            assert!(!directory.exists(&META_LOCK.filepath)?);
            finishes.fetch_add(1, Ordering::SeqCst);
            if fail.load(Ordering::SeqCst) {
                return Err(TantivyError::InvalidArgument("bad marker".to_owned()));
            }
            let bytes = file.read_bytes()?;
            Ok(Arc::new(u32::from_le_bytes(bytes[..4].try_into().unwrap())))
        })))
    }
}

fn fixture() -> crate::Result<(Index, Arc<RetainedMarker>)> {
    let plugin = Arc::new(RetainedMarker::default());
    let mut schema = Schema::builder();
    let field = schema.add_text_field("text", TEXT | STORED);
    let index = Index::builder()
        .schema(schema.build())
        .register_plugin(plugin.clone())
        .open_or_create(plugin.directory.clone())?;
    let mut writer: IndexWriter = index.writer_with_num_threads(1, 15_000_000)?;
    let mut doc = TantivyDocument::new();
    doc.add_text(field, "sample");
    writer.add_document(doc)?;
    writer.commit()?;
    writer.wait_merging_threads()?;
    Ok((index, plugin))
}

#[test]
fn finish_outside_lock_and_publish_only_complete_readers() -> crate::Result<()> {
    let (index, plugin) = fixture()?;
    let reader = index
        .reader_builder()
        .reload_policy(ReloadPolicy::Manual)
        .try_into()?;
    let old = reader.searcher();
    let segment = old.segment_reader(0);
    let state = segment.plugin_reader::<u32>("marker")?.unwrap();
    assert_eq!(*state, MARKER);
    assert!(std::ptr::eq(
        state,
        segment.clone().plugin_reader::<u32>("optional")?.unwrap()
    ));
    assert!(segment.plugin_reader::<String>("marker").is_err());
    assert!(segment.plugin_reader::<u32>("other")?.is_none());
    assert_eq!(plugin.locked_captures.load(Ordering::SeqCst), 1);
    assert_eq!(plugin.finishes.load(Ordering::SeqCst), 1);

    plugin.fail.store(true, Ordering::SeqCst);
    assert!(reader.reload().is_err());
    assert!(std::ptr::eq(
        state,
        reader
            .searcher()
            .segment_reader(0)
            .plugin_reader::<u32>("marker")?
            .unwrap()
    ));
    plugin.fail.store(false, Ordering::SeqCst);
    reader.reload()?;
    assert!(!std::ptr::eq(
        state,
        reader
            .searcher()
            .segment_reader(0)
            .plugin_reader::<u32>("marker")?
            .unwrap()
    ));
    assert_eq!(plugin.locked_captures.load(Ordering::SeqCst), 3);
    assert_eq!(plugin.finishes.load(Ordering::SeqCst), 3);
    Ok(())
}

#[test]
fn captured_components_survive_unlink_before_finish() -> crate::Result<()> {
    let (index, plugin) = fixture()?;
    let raw = Index::open(plugin.directory.clone())?.reader()?.searcher();
    let legacy = raw.segment_reader(0);
    assert!(legacy.plugin_reader::<u32>("marker")?.is_none());

    let segment = index.searchable_segments()?.remove(0);
    let marker = SegmentComponent::Custom("marker".to_owned());
    let optional = SegmentComponent::Custom("optional".to_owned());
    let pending = SegmentReader::capture(&segment, None)?;
    plugin
        .directory
        .delete(&segment.relative_path(marker.clone()))
        .unwrap();
    // A later file with an omitted extension must not enter the captured snapshot.
    assert!(SegmentReader::open(&segment).is_err());
    common::TerminatingWrite::terminate(segment.open_write(optional.clone())?)?;
    let reader = pending.finish()?;
    assert_eq!(reader.plugin_reader::<u32>("marker")?, Some(&MARKER));
    assert_eq!(
        &*reader.open_read(marker.clone())?.read_bytes()?,
        &MARKER.to_le_bytes()
    );
    assert!(matches!(
        reader.open_read(optional),
        Err(OpenReadError::FileDoesNotExist(_))
    ));
    assert_eq!(plugin.space_usage(&reader)?.len(), 1);
    assert!(legacy.open_read(marker).is_err());
    Ok(())
}
