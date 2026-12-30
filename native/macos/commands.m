// Cocoa owns the menu bar and Settings window. The active workspace handles file commands.
#import <AppKit/AppKit.h>
#import <CoreText/CoreText.h>

// Query the installed UI font. Never bundle platform fonts.
bool ox_system_font(char *out, size_t capacity) {
    @autoreleasepool {
        NSFont *font = [NSFont systemFontOfSize:NSFont.systemFontSize];
        NSURL *url = CFBridgingRelease(CTFontCopyAttribute((__bridge CTFontRef)font, kCTFontURLAttribute));
        return url.isFileURL && [url getFileSystemRepresentation:out maxLength:capacity];
    }
}

typedef void (*OXCommand)(unsigned char);
@interface OXCommands : NSObject
@property(nonatomic) OXCommand send;
@property(nonatomic, strong) NSWindow *settings;
@property(nonatomic, strong) NSSegmentedControl *appearance;
@end

static OXCommands *commands;
static NSInteger currentMode;

void ox_set_appearance(unsigned char mode) {
    currentMode = mode;
    NSApp.appearance = mode == 1 ? [NSAppearance appearanceNamed:NSAppearanceNameAqua]
                     : mode == 2 ? [NSAppearance appearanceNamed:NSAppearanceNameDarkAqua] : nil;
    commands.appearance.selectedSegment = mode;
}

extern void ox_document(const char *path);
@implementation OXCommands
- (void)openFilesEvent:(NSAppleEventDescriptor *)event reply:(NSAppleEventDescriptor *)reply {
    NSAppleEventDescriptor *files = [event paramDescriptorForKeyword:keyDirectObject];
    for (NSInteger i = 1; i <= files.numberOfItems; i++) {
        NSURL *url = [[files descriptorAtIndex:i] fileURLValue];
        if (url.isFileURL) ox_document(url.fileSystemRepresentation);
    }
    if (self.send) self.send(6);
}
- (void)openDocument:(id)sender { self.send(3); }
- (void)openLibrary:(id)sender { self.send(4); }
- (void)viewCommand:(NSMenuItem *)sender { self.send((unsigned char)sender.tag); }
- (void)preference:(NSButton *)sender {
    [NSUserDefaults.standardUserDefaults setBool:(sender.state == NSControlStateValueOn) forKey:sender.identifier];
    self.send(13);
}
- (NSButton *)toggle:(NSString *)title key:(NSString *)key {
    NSButton *button = [NSButton checkboxWithTitle:title target:self action:@selector(preference:)];
    button.identifier = key;
    button.state = [NSUserDefaults.standardUserDefaults boolForKey:key] ? NSControlStateValueOn : NSControlStateValueOff;
    return button;
}
- (void)showGuide:(id)sender { self.send(5); }
- (void)changeMode:(NSSegmentedControl *)sender {
    ox_set_appearance((unsigned char)sender.selectedSegment);
    self.send((unsigned char)currentMode);
}
- (void)showSettings:(id)sender {
    if (!self.settings) {
        self.settings = [[NSWindow alloc] initWithContentRect:NSMakeRect(0, 0, 442, 212)
            styleMask:NSWindowStyleMaskTitled | NSWindowStyleMaskClosable
            backing:NSBackingStoreBuffered defer:NO];
        self.settings.title = @"Oxiranyl Settings";
        self.settings.releasedWhenClosed = NO;
        [self.settings center];
        NSTextField *label = [NSTextField labelWithString:@"Appearance"];
        self.appearance = [NSSegmentedControl segmentedControlWithLabels:@[@"System", @"Light", @"Dark"]
            trackingMode:NSSegmentSwitchTrackingSelectOne target:self action:@selector(changeMode:)];
        self.appearance.selectedSegment = currentMode;
        self.appearance.accessibilityLabel = @"Appearance";
        self.appearance.segmentStyle = NSSegmentStyleRounded;
        NSTextField *detail = [NSTextField wrappingLabelWithString:@"System follows your Mac’s appearance. Changes also apply to Structure Library."];
        detail.textColor = NSColor.secondaryLabelColor;
        detail.font = [NSFont systemFontOfSize:NSFont.smallSystemFontSize];
        NSStackView *row = [NSStackView stackViewWithViews:@[label, self.appearance]];
        row.spacing = 16;
        NSStackView *stack = [NSStackView stackViewWithViews:@[row, detail,
            [self toggle:@"Reveal hidden panels at window edges" key:@"OXReveal"],
            [self toggle:@"Reduce motion" key:@"OXStill"]]];
        stack.orientation = NSUserInterfaceLayoutOrientationVertical;
        stack.alignment = NSLayoutAttributeLeading;
        stack.spacing = 12;
        stack.translatesAutoresizingMaskIntoConstraints = NO;
        [self.settings.contentView addSubview:stack];
        [NSLayoutConstraint activateConstraints:@[
            [detail.widthAnchor constraintEqualToConstant:368],
            [stack.centerXAnchor constraintEqualToAnchor:self.settings.contentView.centerXAnchor],
            [stack.centerYAnchor constraintEqualToAnchor:self.settings.contentView.centerYAnchor]
        ]];
    }
    [self.settings makeKeyAndOrderFront:nil];
}
@end

static NSMenuItem *item(NSString *title, SEL action, NSString *key) {
    NSMenuItem *result = [[NSMenuItem alloc] initWithTitle:title action:action keyEquivalent:key];
    result.target = commands;
    return result;
}

// Rust provides the same destinations, labels and grouping as the sidebar.
// AppKit owns keyboard navigation and exposes these entries to VoiceOver.
static NSMenu *navigationMenu;
bool ox_add_destination(unsigned char tag, const char *label, bool separator) {
    if (!commands.send || !NSApp.mainMenu || !label) return false;
    if (!navigationMenu) {
        NSMenu *bar = NSApp.mainMenu;
        NSString *title = [bar itemWithTitle:@"Go"] ? @"Navigate" : @"Go";
        navigationMenu = [[NSMenu alloc] initWithTitle:title];
        NSInteger index = [bar indexOfItemWithTitle:@"View"];
        index = index < 0 ? bar.numberOfItems : index + 1;
        [bar insertItemWithTitle:title action:nil keyEquivalent:@"" atIndex:index].submenu = navigationMenu;
    }
    if ([navigationMenu itemWithTag:tag]) return false;
    NSString *name = [NSString stringWithUTF8String:label];
    if (separator) [navigationMenu addItem:NSMenuItem.separatorItem];
    NSMenuItem *entry = item(name, @selector(viewCommand:), @"");
    entry.tag = tag;
    [navigationMenu addItem:entry];
    return true;
}

bool ox_has_destination(unsigned char tag, const char *label) {
    NSMenuItem *entry = [navigationMenu itemWithTag:tag];
    return entry && entry.target == commands && entry.action == @selector(viewCommand:)
        && [entry.title isEqualToString:[NSString stringWithUTF8String:label]];
}

// Register before AppKit delivers the launch document. Keep cold opens queued
// until the renderer and menu callback are ready.
void ox_prepare_documents(void) {
    @autoreleasepool {
        if (!commands) {
            commands = [OXCommands new];
            // AppKit installs its own default handler as NSApplication starts.
            [NSNotificationCenter.defaultCenter addObserverForName:NSApplicationWillFinishLaunchingNotification
                object:nil queue:nil usingBlock:^(NSNotification *note) {
                    ox_prepare_documents();
                }];
        }
        [NSAppleEventManager.sharedAppleEventManager setEventHandler:commands
            andSelector:@selector(openFilesEvent:reply:) forEventClass:kCoreEventClass
            andEventID:kAEOpenDocuments];
    }
}

void ox_install_commands(OXCommand send, unsigned char mode) {
    ox_prepare_documents();
    if (commands.send) return;
    commands.send = send;
    // Leave the renderer and native traffic lights in their own views.
    for (NSWindow *window in NSApp.windows) {
        if (window.styleMask & NSWindowStyleMaskFullSizeContentView) {
            window.titlebarSeparatorStyle = NSTitlebarSeparatorStyleNone;
        }
    }
    [NSWorkspace.sharedWorkspace.notificationCenter
        addObserverForName:NSWorkspaceAccessibilityDisplayOptionsDidChangeNotification
        object:nil queue:NSOperationQueue.mainQueue usingBlock:^(NSNotification *note) {
            if (commands.send) commands.send(13);
        }];
    ox_set_appearance(mode);
    [NSUserDefaults.standardUserDefaults registerDefaults:@{@"OXReveal": @YES}];
    NSMenu *bar = NSApp.mainMenu;
    if (!bar) NSApp.mainMenu = bar = [NSMenu new];
    NSMenu *application = bar.itemArray.firstObject.submenu;
    if (!application) {
        application = [[NSMenu alloc] initWithTitle:@"Oxiranyl"];
        [bar insertItemWithTitle:@"Oxiranyl" action:nil keyEquivalent:@"" atIndex:0].submenu = application;
        [application addItemWithTitle:@"About Oxiranyl" action:@selector(orderFrontStandardAboutPanel:) keyEquivalent:@""];
        [application addItem:NSMenuItem.separatorItem];
        [application addItemWithTitle:@"Quit Oxiranyl" action:@selector(terminate:) keyEquivalent:@"q"];
    }
    NSInteger index = MIN(2, application.numberOfItems);
    [application insertItem:item(@"Settings…", @selector(showSettings:), @",") atIndex:index];
    [application insertItem:NSMenuItem.separatorItem atIndex:index+1];

    NSMenu *file = [bar itemWithTitle:@"File"].submenu;
    if (!file) {
        file = [[NSMenu alloc] initWithTitle:@"File"];
        [bar insertItemWithTitle:@"File" action:nil keyEquivalent:@"" atIndex:1].submenu = file;
        [file addItemWithTitle:@"Close" action:@selector(performClose:) keyEquivalent:@"w"];
    }
    [file insertItem:item(@"Open…", @selector(openDocument:), @"o") atIndex:0];
    [file insertItem:item(@"Open Structure Library", @selector(openLibrary:), @"") atIndex:1];
    [file insertItem:NSMenuItem.separatorItem atIndex:2];
    // The native Go to Folder field needs standard responder-chain actions.
    // Keep any Edit menu supplied by the windowing backend.
    NSMenu *edit = [bar itemWithTitle:@"Edit"].submenu;
    if (!edit) {
        edit = [[NSMenu alloc] initWithTitle:@"Edit"];
        [bar insertItemWithTitle:@"Edit" action:nil keyEquivalent:@"" atIndex:MIN(2, bar.numberOfItems)].submenu = edit;
    }
    if (![edit itemWithTitle:@"Paste"]) {
        [edit addItemWithTitle:@"Cut" action:@selector(cut:) keyEquivalent:@"x"];
        [edit addItemWithTitle:@"Copy" action:@selector(copy:) keyEquivalent:@"c"];
        [edit addItemWithTitle:@"Paste" action:@selector(paste:) keyEquivalent:@"v"];
        [edit addItemWithTitle:@"Select All" action:@selector(selectAll:) keyEquivalent:@"a"];
    }
    NSMenu *view = [bar itemWithTitle:@"View"].submenu;
    if (!view) {
        view = [[NSMenu alloc] initWithTitle:@"View"];
        [bar insertItemWithTitle:@"View" action:nil keyEquivalent:@"" atIndex:MIN(4, bar.numberOfItems)].submenu = view;
    }
    NSArray *actions = @[@"Find Command…", @"Toggle Sidebar", @"Toggle Inspector", @"Presentation Mode", @"Export View as PNG…", @"Saved Studies…"];
    NSArray *keys = @[@"k", @"1", @"2", @"p", @"e", @"j"];
    for (NSUInteger i = 0; i < actions.count; i++) {
        NSMenuItem *entry = item(actions[i], @selector(viewCommand:), keys[i]);
        entry.tag = 7 + i;
        if (i == 3 || i == 4) entry.keyEquivalentModifierMask = NSEventModifierFlagCommand | NSEventModifierFlagShift;
        [view addItem:entry];
    }
    NSMenu *help = NSApp.helpMenu;
    if (!help) {
        help = [[NSMenu alloc] initWithTitle:@"Help"];
        [bar addItemWithTitle:@"Help" action:nil keyEquivalent:@""].submenu = help;
        NSApp.helpMenu = help;
    }
    [help insertItem:item(@"Oxiranyl Guide", @selector(showGuide:), @"") atIndex:0];
}

// Called from the window's main thread. Respect system Reduce Motion even
// when the application preference is off.
unsigned char ox_preferences(void) {
    NSUserDefaults *prefs = NSUserDefaults.standardUserDefaults;
    return ([prefs boolForKey:@"OXReveal"] ? 1 : 0) |
           (([prefs boolForKey:@"OXStill"] || NSWorkspace.sharedWorkspace.accessibilityDisplayShouldReduceMotion) ? 2 : 0) |
           (NSWorkspace.sharedWorkspace.accessibilityDisplayShouldReduceTransparency ? 4 : 0) |
           (NSWorkspace.sharedWorkspace.accessibilityDisplayShouldIncreaseContrast ? 8 : 0);
}

// Draw template symbols using AppKit. Cache only coverage in the renderer
// so the same texture works in both appearances.
void ox_symbol(const char *name, unsigned char *alpha) {
    @autoreleasepool {
        NSImage *icon = [NSImage imageWithSystemSymbolName:[NSString stringWithUTF8String:name] accessibilityDescription:nil];
        if (!icon || icon.size.width <= 0 || icon.size.height <= 0) return;
        NSBitmapImageRep *bitmap = [[NSBitmapImageRep alloc] initWithBitmapDataPlanes:NULL
            pixelsWide:48 pixelsHigh:48 bitsPerSample:8 samplesPerPixel:4 hasAlpha:YES isPlanar:NO
            colorSpaceName:NSDeviceRGBColorSpace bytesPerRow:192 bitsPerPixel:32];
        if (!bitmap) return;
        [NSGraphicsContext saveGraphicsState];
        NSGraphicsContext.currentContext = [NSGraphicsContext graphicsContextWithBitmapImageRep:bitmap];
        NSRectFillUsingOperation(NSMakeRect(0,0,48,48), NSCompositingOperationClear);
        CGFloat scale = 48.0 / MAX(icon.size.width,icon.size.height);
        CGFloat w = scale * icon.size.width, h = scale * icon.size.height;
        [icon drawInRect:NSMakeRect((48-w)/2,(48-h)/2,w,h)];
        [NSGraphicsContext restoreGraphicsState];
        for (NSUInteger i=0; i<48*48; ++i) alpha[i] = bitmap.bitmapData[4*i+3];
    }
}

// Only reached by the explicit --check-085 regression. Cancel this app's
// attached panel without driving the system pointer, keyboard, or clipboard.
unsigned char ox_check_cancel_panel(unsigned char expectOpen) {
    NSMenu *edit = [NSApp.mainMenu itemWithTitle:@"Edit"].submenu;
    if ([edit itemWithTitle:@"Paste"].action != @selector(paste:)) return 0;
    for (NSWindow *window in NSApp.windows) {
        NSWindow *sheet = window.attachedSheet;
        if (![sheet isKindOfClass:NSSavePanel.class]) continue;
        if ([sheet isKindOfClass:NSOpenPanel.class] != expectOpen) return 0;
        dispatch_async(dispatch_get_main_queue(), ^{
            [(NSSavePanel *)sheet cancel:nil];
        });
        return 1;
    }
    return 0;
}
