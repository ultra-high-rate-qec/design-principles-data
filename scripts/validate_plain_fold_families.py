#!/usr/bin/env python3
"""Validate the separated family catalogues and their combined index."""
import argparse
import copy
from pathlib import Path
from fold_common import checksums
import validate_plain_fold_j3l8 as j3l8
import validate_plain_fold_j3l10 as j3l10
import validate_plain_fold_j4l10 as j4l10
import validate_plain_fold_j4l12 as j4l12

DEFAULT = Path(__file__).resolve().parents[1]/'codes/plain_fold'
FAMILIES = (('j3l8', (3, 8), j3l8), ('j3l10', (3, 10), j3l10),
            ('j4l10', (4, 10), j4l10), ('j4l12', (4, 12), j4l12))


def combined_entry(row, family):
    entry=copy.deepcopy(row)
    entry['family']=family
    entry.setdefault('selected',True)
    for key in ('parent_cpm','definition','distance_record'):
        entry[key]['path']=family+'/'+entry[key]['path']
    return entry


def validate_catalogue(root=DEFAULT):
    root=root.resolve()
    cat=j3l8.read(root/'catalogue.json')
    j3l8.require(cat['schema']=='plain-folded-pp-family-index-v2','Wrong family-index schema')
    checksums(root)
    j3l8.require([f['id'] for f in cat['families']]==[f[0] for f in FAMILIES],'Missing or mixed family catalogue')
    combined=[]
    for family,(_,params,validator) in zip(cat['families'],FAMILIES):
        folder=root/family['id']
        path=j3l8.referenced(root,family['catalogue'])
        j3l8.require(path==folder/'catalogue.json','Wrong family catalogue path')
        count=validator.validate_catalogue(folder)
        rows=j3l8.read(path)['codes']
        exact=sum(r['distance_status']=='exact' for r in rows)
        j3l8.require((family['J'],family['L'])==params and family['total_count']==count and
            family['exact_count']==exact and family['bounded_count']==count-exact,'Family count/label mismatch')
        j3l8.require(all((r['J'],r['L'])==params for r in rows),'Mixed families')
        j3l8.require(family['selected_count']==sum(r.get('selected',True) for r in rows),'Wrong selected count')
        combined.extend(combined_entry(row,family['id']) for row in rows)
    j3l8.require(cat['codes']==combined,'Combined index differs from its family catalogues')
    j3l8.require(cat['total_count']==len(combined) and len({r['task_id'] for r in combined})==len(combined),'Missing or duplicate code')
    j3l8.require(cat['exact_count']==sum(r['distance_status']=='exact' for r in combined) and
        cat['bounded_count']==len(combined)-cat['exact_count'],'Wrong exact/bounded counts')
    j3l8.require(cat['selected_count']==sum(r['selected'] for r in combined) and cat['excluded_pending']==[],
                  'Wrong completion or selection metadata')
    return len(combined)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--directory',type=Path,default=DEFAULT)
    root=p.parse_args().directory
    count=validate_catalogue(root)
    cat=j3l8.read(root/'catalogue.json')
    print('OK:',count,'plain-fold realizations across separate families;',
          cat['exact_count'],'exact folded distances and',cat['bounded_count'],'bounded')
