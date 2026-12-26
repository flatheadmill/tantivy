use std::any::Any;
use std::collections::BTreeMap;
use std::sync::Arc;

use crate::directory::FileSlice;
use crate::index::{SegmentComponent, SegmentId};
use crate::schema::Schema;
use crate::{DocId, Segment, TantivyError};

/// Immutable, plugin-defined data shared by the clones of one segment reader.
pub type PluginReader = dyn Any + Send + Sync;

/// Parse captured files without keeping a reference to the segment, reader or directory.
/// The returned state is available via
/// [`SegmentReader::plugin_reader`](crate::SegmentReader::plugin_reader).
pub type PendingPluginReader = Box<dyn FnOnce() -> crate::Result<Arc<PluginReader>> + Send>;

/// Restricted access to one custom plugin's files during reader construction.
///
/// Capture file handles here. Move the handles and any schema or segment facts
/// needed for validation into the [`PendingPluginReader`].
pub struct PluginReaderContext<'a> {
    segment: &'a Segment,
    files: BTreeMap<String, Option<FileSlice>>,
}

impl PluginReaderContext<'_> {
    /// The schema of the source index.
    pub fn schema(&self) -> Schema {
        self.segment.schema()
    }

    /// The source segment's ID.
    pub fn segment_id(&self) -> SegmentId {
        self.segment.id()
    }

    /// Number of documents including deleted documents.
    pub fn max_doc(&self) -> DocId {
        self.segment.meta().max_doc()
    }

    /// Pin a component owned by this plugin. Repeated calls clone the same slice.
    /// The plugin may handle a missing optional file; propagate other errors.
    pub fn open_read(&mut self, extension: &str) -> crate::Result<FileSlice> {
        let slot = self.files.get_mut(extension).ok_or_else(|| {
            TantivyError::InvalidArgument(format!("Plugin does not own extension {extension:?}"))
        })?;
        if let Some(file) = slot {
            return Ok(file.clone());
        }
        let file = self
            .segment
            .open_read(SegmentComponent::Custom(extension.to_owned()))?;
        *slot = Some(file.clone());
        Ok(file)
    }
}

pub(crate) struct CapturedPlugin {
    files: BTreeMap<String, Option<FileSlice>>,
    finish: PendingPluginReader,
}

pub(crate) struct RetainedComponent {
    pub(crate) file: Option<FileSlice>,
    pub(crate) reader: Arc<PluginReader>,
}

impl CapturedPlugin {
    pub(crate) fn capture(segment: &Segment) -> crate::Result<Vec<Self>> {
        let mut captured = Vec::new();
        for plugin in segment.index().custom_plugins() {
            let mut ctx = PluginReaderContext {
                segment,
                files: plugin
                    .extensions()
                    .iter()
                    .map(|&ext| (ext.to_owned(), None))
                    .collect(),
            };
            if let Some(finish) = plugin.capture_reader(&mut ctx)? {
                if ctx.files.is_empty() {
                    return Err(TantivyError::InvalidArgument(
                        "A retained reader requires an extension for lookup".to_owned(),
                    ));
                }
                captured.push(Self {
                    files: ctx.files,
                    finish,
                });
            }
        }
        Ok(captured)
    }

    pub(crate) fn finish(
        self,
        components: &mut BTreeMap<String, RetainedComponent>,
    ) -> crate::Result<()> {
        let reader = (self.finish)()?;
        for (extension, file) in self.files {
            components.insert(
                extension,
                RetainedComponent {
                    file,
                    reader: reader.clone(),
                },
            );
        }
        Ok(())
    }
}
