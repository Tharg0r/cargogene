extern crate gpui_kit as gpui;

mod coding_sequences;
mod protein;
mod protein_document;
mod protein_lookup;
mod protein_structure;
mod structure_panel;
mod ui;
mod workbench;
use gpui::*;
use workbench::{LookupProtein, LookupStructure, Open, OpenCramWithReference, Workbench};

actions!(cargogene, [Quit]);

fn main() {
    application().with_assets(assets::Assets).run(|cx| {
        init(cx);
        let shortcut = if cfg!(target_os = "macos") {
            "cmd-o"
        } else {
            "ctrl-o"
        };
        cx.bind_keys([KeyBinding::new(shortcut, Open, None)]);
        cx.on_action(|_: &Quit, cx| cx.quit());
        #[cfg(target_os = "macos")]
        cx.bind_keys([KeyBinding::new("cmd-q", Quit, None)]);
        cx.set_menus([
            Menu::new("cargogene").items([MenuItem::action("Quit cargogene", Quit)]),
            Menu::new("File").items([
                MenuItem::action("Open…", Open),
                MenuItem::action("Open CRAM with Reference…", OpenCramWithReference),
                MenuItem::action("Look Up Protein…", LookupProtein),
                MenuItem::action("Open Structure Viewer", LookupStructure),
            ]),
        ]);
        cx.on_window_closed(|cx, _| {
            if cx.windows().is_empty() {
                cx.quit();
            }
        })
        .detach();
        let options = WindowOptions {
            window_bounds: Some(WindowBounds::centered(None, size(px(960.), px(640.)), cx)),
            titlebar: Some(TitlebarOptions {
                title: Some("cargogene".into()),
                ..Default::default()
            }),
            ..Default::default()
        };
        open_window(options, cx, |window, cx| {
            cx.new(|cx| Workbench::new(window, cx))
        })
        .expect("Cannot open the workbench window");
        cx.activate(true);
    });
}
