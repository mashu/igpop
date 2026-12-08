// Analyses kept on this computer between visits.
//
// The tables of a run and what was set about them are written to the
// browser's own storage for this page (the origin private file system):
// a folder per analysis, with its files and one description,
// `analysis.json`. Nothing leaves the computer.
//
// The layout is the one of the immunediscover web app, so that the two
// can share it when igpop becomes one of its steps: `analyses/<id>/`
// holds `analysis.json` and `files/<name>`. Here it lies under `igpop/`,
// because both apps are served from the same origin.

const DESCRIPTION = 'analysis.json';

/** A folder of the browser's storage for this page. */
class StoredFolder {
  constructor(handle) {
    this.handle = handle;
  }

  async names() {
    const names = [];
    for await (const name of this.handle.keys()) names.push(name);
    return names;
  }

  async folder(name) {
    return new StoredFolder(await this.handle.getDirectoryHandle(name, { create: true }));
  }

  async read(name) {
    try {
      return await (await (await this.handle.getFileHandle(name)).getFile()).text();
    } catch {
      return null;
    }
  }

  async write(name, text) {
    const file = await this.handle.getFileHandle(name, { create: true });
    const writable = await file.createWritable();
    await writable.write(text);
    await writable.close();
  }

  async remove(name) {
    try {
      await this.handle.removeEntry(name, { recursive: true });
    } catch {
      // Not there: nothing to remove.
    }
  }
}

/** The folder of the analyses in the browser's storage, or null where
 *  the browser has none that a page can write to. */
export async function storedFolder() {
  try {
    const root = await navigator.storage.getDirectory();
    const app = await root.getDirectoryHandle('igpop', { create: true });
    const handle = await app.getDirectoryHandle('analyses', { create: true });
    const probe = await handle.getFileHandle('.probe', { create: true });
    if (typeof probe.createWritable !== 'function') return null;
    await handle.removeEntry('.probe');
    return new StoredFolder(handle);
  } catch {
    return null;
  }
}

/** A name for a new analysis that no other has. */
export const newId = () => `${Date.now().toString(36)}-${Math.random().toString(36).slice(2, 8)}`;

/** The analyses kept in a folder. */
export class Kept {
  constructor(folder) {
    this.folder = folder;
    this.last = Promise.resolve();
  }

  /** One thing after the other: two saves never write at once. */
  inTurn(work) {
    const next = this.last.then(work, work);
    this.last = next.catch(() => {});
    return next;
  }

  /** The descriptions of what is kept, the one worked on last first. */
  list() {
    return this.inTurn(async () => {
      const found = [];
      for (const id of await this.folder.names()) {
        const about = await this.about(id);
        if (about) found.push({ id, ...about });
      }
      return found.sort((a, b) => b.updated - a.updated);
    });
  }

  async about(id) {
    try {
      const text = await (await this.folder.folder(id)).read(DESCRIPTION);
      return text ? JSON.parse(text) : null;
    } catch {
      return null;
    }
  }

  /** Keep an analysis. `about` is its description (anything that can be
   *  written as JSON); `files` are its files as { name: text }, given
   *  when they are new and left out when only the description changed. */
  save(id, about, files = null) {
    return this.inTurn(async () => {
      const folder = await this.folder.folder(id);
      const before = files ? null : await this.about(id);
      if (!files && !before) return null;
      if (files) {
        const store = await folder.folder('files');
        for (const [name, text] of Object.entries(files)) await store.write(name, text);
      }
      const described = {
        ...about,
        updated: Date.now(),
        files: files ? Object.keys(files) : before.files,
        bytes: files ? Object.values(files).reduce((sum, text) => sum + text.length, 0) : before.bytes,
      };
      // The description last: it only names files that are there.
      await folder.write(DESCRIPTION, JSON.stringify(described));
      return described;
    });
  }

  /** An analysis as it was kept: { about, files }, or null if it is gone
   *  or incomplete. */
  open(id) {
    return this.inTurn(async () => {
      const about = await this.about(id);
      if (!about) return null;
      const store = await (await this.folder.folder(id)).folder('files');
      const files = {};
      for (const name of about.files || []) {
        const text = await store.read(name);
        if (text == null) return null;
        files[name] = text;
      }
      return { about, files };
    });
  }

  remove(id) {
    return this.inTurn(() => this.folder.remove(id));
  }
}
