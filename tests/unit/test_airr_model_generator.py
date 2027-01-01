"""Verify that the AIRR model generator reproduces usable checked-in models."""

import ast
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import vdjbase_create_airr_classes as generator


ROOT = Path(__file__).resolve().parents[2]
GENERATED = ('miairr_mixin.py', 'vdjbase_airr_model.py', 'genomic_airr_model.py')


class AirrModelGeneratorTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory(prefix='digby-airr-generator-')
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name) / 'generated'
        self.root.mkdir()
        self.db = self.root / 'db'
        self.db.mkdir()

    def test_full_generation_reproduces_models_and_their_behavior(self):
        result = subprocess.run([sys.executable, str(ROOT / 'vdjbase_create_airr_classes.py')],
                                cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)

        for name in GENERATED:
            with self.subTest(model=name):
                generated = (self.db / name).read_text(encoding='utf-8')
                compile(generated, name, 'exec')
                current = (ROOT / 'db' / name).read_text(encoding='utf-8')
                generated_classes = [ast.dump(node) for node in ast.parse(generated).body
                                     if isinstance(node, ast.ClassDef)]
                current_classes = [ast.dump(node) for node in ast.parse(current).body
                                   if isinstance(node, ast.ClassDef)]
                self.assertEqual(generated_classes, current_classes, f'{name} model definitions changed')
                self.assertEqual(generated, current,
                                 f'{name} differs from regenerated output')

        (self.db / '__init__.py').write_text('', encoding='utf-8')
        for name in ('genomic_db.py', 'genomic_db_functions.py', 'genomic_ref.py', 'genomic_exceptions.py',
                     'vdjbase_model.py', 'qtl_model.py', 'db_propertymixin.py'):
            shutil.copyfile(ROOT / 'db' / name, self.db / name)
        alias = Path(self.directory.name) / 'alias'
        if os.name == 'nt':
            subprocess.run([os.environ['COMSPEC'], '/c', 'mklink', '/J', str(alias), str(self.root)],
                           check=True, capture_output=True, text=True)
        else:
            alias.symlink_to(self.root, target_is_directory=True)
        env = dict(os.environ, PYTHONPATH=os.pathsep.join((str(self.root), str(ROOT))))
        for working_dir in (self.root, alias):
            with self.subTest(working_dir=working_dir):
                result = subprocess.run(
                    [sys.executable, '-c',
                     'from pathlib import Path; import db.genomic_airr_model, db.vdjbase_airr_model; '
                     'assert Path(db.genomic_airr_model.__file__).resolve().parent == (Path.cwd() / "db").resolve(); '
                     'assert Path(db.vdjbase_airr_model.__file__).resolve().parent == (Path.cwd() / "db").resolve(); '
                     'from sqlalchemy.orm import configure_mappers; configure_mappers()'],
                    cwd=working_dir, env=env, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        result = subprocess.run(
            [sys.executable, '-m', 'unittest', 'tests.unit.test_genomic_relationships'],
            cwd=self.root, env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_invalid_schema_does_not_overwrite_existing_models(self):
        paths = {name: self.db / name for name in GENERATED}
        for path in paths.values():
            path.write_text('existing model\n', encoding='utf-8')
        invalid = {'category': 'airrseq', 'simple_name': 'invalid name',
                   'existing VDJbase attribute': '', 'type': 'string', 'list': 'FALSE'}

        with patch.object(generator, 'read_definition_data', return_value={'Sample': {'invalid': invalid}}), \
                patch.object(generator, 'mixin_classes_file', str(paths['miairr_mixin.py'])), \
                patch.object(generator, 'vdjbase_classes_file', str(paths['vdjbase_airr_model.py'])), \
                patch.object(generator, 'genomic_classes_file', str(paths['genomic_airr_model.py'])):
            with self.assertRaisesRegex(ValueError, 'invalid name'):
                generator.main()

        for path in paths.values():
            self.assertEqual(path.read_text(encoding='utf-8'), 'existing model\n')

    def test_duplicate_schema_attributes_do_not_overwrite_models(self):
        paths = {name: self.db / name for name in GENERATED}
        for path in paths.values():
            path.write_text('existing model\n', encoding='utf-8')
        first = {'category': 'airrseq', 'simple_name': 'first', 'existing VDJbase attribute': 'same',
                 'type': 'string', 'list': 'FALSE'}
        second = dict(first, simple_name='second')

        with patch.object(generator, 'read_definition_data', return_value={'Sample': {'first': first, 'second': second}}), \
                patch.object(generator, 'mixin_classes_file', str(paths['miairr_mixin.py'])), \
                patch.object(generator, 'vdjbase_classes_file', str(paths['vdjbase_airr_model.py'])), \
                patch.object(generator, 'genomic_classes_file', str(paths['genomic_airr_model.py'])):
            with self.assertRaisesRegex(ValueError, 'Duplicate attribute'):
                generator.main()

        for path in paths.values():
            self.assertEqual(path.read_text(encoding='utf-8'), 'existing model\n')


if __name__ == '__main__':
    unittest.main()
