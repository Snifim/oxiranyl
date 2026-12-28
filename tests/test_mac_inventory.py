"""Public file layout and failure controls, portable without Apple tools."""
from base64 import urlsafe_b64encode
import hashlib
from pathlib import Path
import tempfile
import unittest

import mac_inventory as bundle


class MacAssets(unittest.TestCase):
    def test_worker_sibling_inventory(self):
        with tempfile.TemporaryDirectory() as scratch:
            root = Path(scratch)
            assets = {bundle.LIB+"library_boot.py",bundle.PROP+"worker.py",bundle.CF+"__init__.py"}
            for prefix, packages in bundle.PACKAGES.items():
                for name, modules in packages.items():
                    for child in (*modules, name+".dist-info"):
                        (root/prefix/child).mkdir(parents=True)
            (root/bundle.LIB/"python").mkdir()
            for file in assets:
                (root/file).parent.mkdir(parents=True,exist_ok=True)
                (root/file).write_bytes(b"fixture")
            bundle.check_import_roots(root,assets,False)
            for prefix in bundle.PACKAGES:
                for child in ("stale.py","extra.pth","extra"):
                    path=root/prefix/child
                    if child=="extra":
                        path.mkdir()
                    else:
                        path.touch()
                    with self.assertRaises(ValueError):
                        bundle.check_import_roots(root,assets,False)
                    path.rmdir() if path.is_dir() else path.unlink()
                modules=next(iter(bundle.PACKAGES[prefix].values()))
                path=root/prefix/modules[0]
                path.rmdir()
                with self.assertRaises(ValueError):
                    bundle.check_import_roots(root,assets,False)
                path.touch()
                with self.assertRaises(ValueError):
                    bundle.check_import_roots(root,assets,False)
                path.unlink()
                try:
                    path.symlink_to(root/bundle.LIB/"python",target_is_directory=True)
                except (NotImplementedError, OSError):
                    # Windows may require additional permission to create a directory link.
                    pass
                else:
                    with self.assertRaises(ValueError):
                        bundle.check_import_roots(root,assets,False)
                    path.unlink()
                path.mkdir()
            (root/bundle.PROP/"amber").mkdir()
            with self.assertRaises(ValueError):
                bundle.check_import_roots(root,assets,False)
            bundle.check_import_roots(root,assets,True)

    def test_missing_extra_stale_and_linked_worker(self):
        with tempfile.TemporaryDirectory() as scratch:
            root=Path(scratch)
            folder=root/bundle.CF
            folder.mkdir(parents=True)
            target=folder/"lazy.py"
            target.write_bytes(b"current")
            expected={bundle.CF+"lazy.py":bundle.sha(b"current")}
            self.assertEqual(bundle.check_assets(root,expected),expected)
            bundle.check_module_files(root,bundle.CF,expected)
            target.write_bytes(b"old")
            with self.assertRaisesRegex(ValueError,"differs"):
                bundle.check_assets(root,expected)
            target.unlink()
            with self.assertRaisesRegex(ValueError,"Missing"):
                bundle.check_assets(root,expected)
            target.write_bytes(b"current")
            (folder/"extra.py").write_bytes(b"duplicate")
            with self.assertRaisesRegex(ValueError,"inventory"):
                bundle.check_module_files(root,bundle.CF,expected)
            with self.assertRaisesRegex(ValueError,"Invalid"):
                bundle.regular(root,"../other")
            try:
                (folder/"old.py").symlink_to(target)
            except (NotImplementedError,OSError):
                # Windows can forbid symlink creation for the current account.
                return
            with self.assertRaisesRegex(ValueError,"Linked"):
                bundle.regular(root,bundle.CF+"old.py")

    def test_wrong_build_revision_and_executable(self):
        rev="a"*40
        meta=dict(gitCommit=rev, dirty=False, application="0.94.0",build="59",buildDateUTC="2026-12-28")
        p=dict(CFBundleShortVersionString="0.94.0",CFBundleVersion="59",
               CFBundleExecutable="Oxiranyl",LSMinimumSystemVersion="14.0")
        bundle.check_build(meta,p,"0.94.0",rev)
        for field,value in (("dirty",True),("dirty",None),("gitCommit","b"*40),("build","58"),
                            ("application","0.93.0"),("buildDateUTC","2026-13-40")):
            with self.assertRaises(ValueError):
                bundle.check_build(dict(meta,**{field:value}),p,"0.94.0",rev)
        with self.assertRaises(ValueError):
            bundle.check_build(meta,dict(p,CFBundleExecutable="Other"),"0.94.0",rev)
        libs="test:\n\t/usr/lib/mock.dylib (compatibility version 1)\n"
        bundle.check_binary_info("arm64\n",libs)
        for arch,deps in (("x86_64",libs), ("arm64",libs+"\t/opt/local/mock.dylib\n"),("arm64","test:")):
            with self.assertRaises(ValueError):
                bundle.check_binary_info(arch,deps)

    def test_distribution_content_and_amber_profile(self):
        with tempfile.TemporaryDirectory() as scratch:
            root=Path(scratch)
            self.assertIsNone(bundle.amber_inventory(root,False))
            with self.assertRaises(ValueError):
                bundle.amber_inventory(root,True)
            with self.assertRaisesRegex(ValueError,"version"):
                bundle.wheel_inventory(root)
            info="example-1.dist-info"
            rows=[info+"/RECORD,,"]
            for path in ("mock/__init__.py","mock/empty",info+"/METADATA",info+"/WHEEL"):
                p=root/path
                p.parent.mkdir(exist_ok=True)
                raw=b"" if path.endswith("empty") else b"example"
                p.write_bytes(raw)
                digest=urlsafe_b64encode(hashlib.sha256(raw).digest()).decode().rstrip("=")
                rows.append(f"{path},sha256={digest},{len(raw)}")
            inventory=root/info/"RECORD"
            inventory.write_text("\n".join(rows))
            def read():
                return bundle.distribution(root,"example-1",("mock",))
            self.assertEqual(read()["matchedFiles"],4)
            for invalid in (rows+rows[:1],rows+["mock/../missing,,"],rows[:-1]):
                inventory.write_text("\n".join(invalid))
                with self.assertRaises(ValueError):
                    read()
            inventory.write_text("\n".join(rows))
            (root/"mock"/"__init__.py").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError,"Changed"):
                read()
            (root/"mock"/"__init__.py").unlink()
            with self.assertRaisesRegex(ValueError,"Missing"):
                read()

    def test_public_and_local_asset_rules(self):
        recipe=Path("native/macos/library.sh").read_text(encoding="utf-8")
        public=bundle.external_pins(recipe,False)
        local=bundle.external_pins(recipe,True)
        self.assertEqual(set(local)-set(public),{bundle.CF+k for k in bundle.MODEL_FILES})
        self.assertIn("MacOS/vina",public)
        with self.assertRaises(ValueError):
            bundle.external_pins(recipe+recipe,True)
        with self.assertRaises(ValueError):
            bundle.external_pins(recipe.replace(public["MacOS/vina"],"missing"),False)
