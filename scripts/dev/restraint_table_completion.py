"""Validate saved calculation artifacts before comparing restraint tables."""
import re
from pathlib import Path


def completed(directory, *, takanawa=False, artifacts=('lst', 'res', 'fcf')):
    directory = Path(directory)
    for ext in artifacts:
        path = directory / f't.{ext}'
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f'{path}: missing or empty')
    text = (directory / 't.lst').read_text(encoding='latin-1')
    if not re.search(r'^ \+\s+\S+\s+finished at[^\n]+Total elapsed time:', text, re.M):
        raise ValueError(f'{directory}: missing completion marker')
    if takanawa and any(line.lstrip().startswith('**') and
                         not line.lstrip()[2:].lstrip().lower().startswith(
                             ('warning', 'cell contents from unit instruction and atom list do not agree'))
                         for line in text.splitlines()):
        raise ValueError(f'{directory}: error in listing')
    return text
