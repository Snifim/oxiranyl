// A dedicated native window for Oxiranyl's local library, with no remote page navigation.
import AppKit
import WebKit

final class LibraryWindow: NSObject, NSApplicationDelegate, WKNavigationDelegate, WKUIDelegate, WKDownloadDelegate, WKScriptMessageHandler {
    var window: NSWindow!
    var view: WKWebView!
    let home = URL(string: CommandLine.arguments[1])!
    func applicationDidFinishLaunching(_ notification: Notification) {
        guard home.scheme == "http", home.host == "127.0.0.1", home.path.hasPrefix("/library") else {
            NSApp.terminate(nil)
            return
        }
        let menu = NSMenu()
        NSApp.mainMenu = menu
        let application = NSMenu()
        menu.addItem(withTitle:"", action:nil, keyEquivalent:"").submenu = application
        application.addItem(withTitle:"Settings…",action:#selector(showSettings),keyEquivalent:",").target = self
        application.addItem(.separator())
        application.addItem(withTitle:"Quit Structure Library",action:#selector(NSApplication.terminate(_:)),keyEquivalent:"q")
        let file = NSMenu(title:"File")
        menu.addItem(withTitle:"", action:nil, keyEquivalent:"").submenu = file
        file.addItem(withTitle:"Import Files…",action:#selector(importFiles),keyEquivalent:"o").target = self
        file.addItem(.separator())
        file.addItem(withTitle:"Close",action:#selector(NSWindow.performClose(_:)),keyEquivalent:"w")
        let edit = NSMenu(title:"Edit")
        menu.addItem(withTitle:"", action:nil, keyEquivalent:"").submenu = edit
        for (title, key, action) in [("Cut","x","cut:"), ("Copy","c","copy:"), ("Paste","v","paste:"), ("Select All","a","selectAll:")] {
            edit.addItem(withTitle:title,action:Selector(action),keyEquivalent:key)
        }
        edit.addItem(.separator())
        edit.addItem(withTitle:"Find…",action:#selector(findRecord),keyEquivalent:"f").target = self
        window = NSWindow(contentRect: NSRect(x:0,y:0,width:1360,height:830),
                          styleMask: [.titled,.closable,.miniaturizable,.resizable], backing:.buffered, defer:false)
        window.isReleasedWhenClosed = false
        window.title = "Oxiranyl — Structure Library"
        window.minSize = NSSize(width:840,height:540)
        window.center()
        let config = WKWebViewConfiguration()
        config.userContentController.add(self, name:"appearance")
        config.websiteDataStore = .nonPersistent()
        view = WKWebView(frame:window.contentView!.bounds,configuration:config)
        view.navigationDelegate = self
        view.uiDelegate = self
        window.contentView = view
        window.makeKeyAndOrderFront(nil)
        NSApp.activate(ignoringOtherApps:true)
        view.load(URLRequest(url:home))
    }
    @objc func showSettings() {
        view.evaluateJavaScript("document.getElementById('settings').click()")
    }
    @objc func findRecord() {
        view.evaluateJavaScript("if(tab===4)showTab(0);closeView();document.getElementById('query').select()")
    }
    @objc func importFiles() {
        view.evaluateJavaScript("if (!document.querySelector('dialog[open]')) document.getElementById('files').click()")
    }
    func userContentController(_ controller: WKUserContentController, didReceive message: WKScriptMessage) {
        guard message.frameInfo.isMainFrame, message.frameInfo.request.url?.host == home.host,
              message.frameInfo.request.url?.port == home.port, let mode = message.body as? String else { return }
        switch mode {
        case "dark": NSApp.appearance = NSAppearance(named:.darkAqua)
        case "light": NSApp.appearance = NSAppearance(named:.aqua)
        case "system": NSApp.appearance = nil
        default: break
        }
    }
    func applicationShouldTerminateAfterLastWindowClosed(_ sender: NSApplication) -> Bool { true }
    func webView(_ webView: WKWebView, decidePolicyFor action: WKNavigationAction,
                 decisionHandler: @escaping (WKNavigationActionPolicy) -> Void) {
        guard let url = action.request.url else { decisionHandler(.cancel); return }
        if action.shouldPerformDownload && ["blob","data"].contains(url.scheme ?? "") {
            decisionHandler(.download)
        } else if url.scheme == home.scheme && url.host == home.host && url.port == home.port {
            decisionHandler(action.shouldPerformDownload ? .download : .allow)
        } else {
            if action.navigationType == .linkActivated && url.scheme == "https" { NSWorkspace.shared.open(url) }
            decisionHandler(.cancel)
        }
    }
    func webView(_ webView: WKWebView, navigationAction: WKNavigationAction, didBecome download: WKDownload) {
        download.delegate = self
    }
    func download(_ download: WKDownload, decideDestinationUsing response: URLResponse,
                  suggestedFilename: String, completionHandler: @escaping (URL?) -> Void) {
        let panel = NSSavePanel()
        panel.nameFieldStringValue = (suggestedFilename as NSString).lastPathComponent
        panel.beginSheetModal(for:window) { result in completionHandler(result == .OK ? panel.url : nil) }
    }
    func webView(_ webView: WKWebView, runOpenPanelWith parameters: WKOpenPanelParameters,
                 initiatedByFrame frame: WKFrameInfo, completionHandler: @escaping ([URL]?) -> Void) {
        let panel = NSOpenPanel()
        panel.allowsMultipleSelection = parameters.allowsMultipleSelection
        panel.beginSheetModal(for:window) { result in completionHandler(result == .OK ? panel.urls : nil) }
    }
}
let app = NSApplication.shared
let delegate = LibraryWindow()
app.delegate = delegate
app.setActivationPolicy(.regular)
app.run()
