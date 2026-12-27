import pathlib, re, math, sys, yaml
base=pathlib.Path('/home/star/yuanhe_validate')
def parse_sdf_xyz(path):
    lines=path.read_text().splitlines()
    nat=int(lines[3][:3])
    pts=[]
    for l in lines[4:4+nat]:
        pts.append((float(l[0:10]),float(l[10:20]),float(l[20:30])))
    return pts
def pdb_residues(path):
    res={}
    for l in path.read_text().splitlines():
        if l.startswith(('ATOM','HETATM')):
            try: x=float(l[30:38]); y=float(l[38:46]); z=float(l[46:54])
            except: continue
            ch=l[21]; rs=int(l[22:26]); rn=l[17:20].strip()
            res.setdefault((ch,rs,rn),[]).append((x,y,z))
    return res
for d in sorted((base/'dekois_meta').iterdir()):
    if not d.is_dir(): continue
    name=d.name
    # parse target
    t=d/'target.yaml'
    if not t.exists(): continue
    txt=t.read_text()
    cfg=yaml.safe_load(txt)
    pdb=cfg['structures']['primary']['pdb_id']
    ch=cfg['structures']['primary']['chain']
    seq=cfg.get('native_sequence','')
    unp=cfg.get('uniprot','')
    # mapping csv
    csvp=base/'vet_root/runs'/f'vet_{name}'/'reference'/f'residue_map_{pdb}_{ch}.csv'
    if not csvp.exists():
        # try any residue_map
        cand=list((base/'vet_root/runs'/f'vet_{name}'/'reference').glob('residue_map_*.csv'))
        csvp=cand[0] if cand else None
    if not csvp: print(name,'NO_MAP'); continue
    rows={}
    for line in csvp.read_text().splitlines()[1:]:
        parts=line.split(',')
        if len(parts)<10 or not parts[4].strip(): continue
        try: auth=int(parts[4]); 
        except: continue
        unp_res=parts[7].strip()
        rows[auth]=(int(unp_res) if unp_res and unp_res!='.' else None, parts[9].strip().lower()=='true')
    # contacts
    rec=pdb_residues(d/f'{pdb}.pdb')
    lig=parse_sdf_xyz(base/'dekois_ligands'/f'{name}.sdf')
    contacts=[]
    for (c,rs,rn),ats in rec.items():
        if c!=ch: continue
        dmin=min(math.dist(a,b) for a in ats for b in lig)
        if dmin<=4.5: contacts.append((rs,rn,dmin))
    mapped=[]; skipped=[]
    for rs,rn,dmin in contacts:
        info=rows.get(rs)
        if info and info[0] is not None and info[1]:
            mapped.append(info[0])
        else:
            skipped.append(rs)
    mapped=sorted(set(mapped))
    if not mapped:
        print(name,'NO_MAPPED_CONTACTS', 'contacts',len(contacts),'skipped',len(skipped)); continue
    # replace empty region block with populated
    new_region=f'''region:
  contact_cutoff_A: 4.5
  sides:
    - name: pocket
      chain: {ch}
      native_residues: {mapped}
      note: "residues within 4.5 A of the deposited crystal ligand, UniProt numbering"
  box_padding_A: 5.0
  box_min_size_A: 14.0
  box_max_size_A: 30.0
'''
    # remove existing region block up to membrane
    lines=txt.splitlines(True); out=[]; skip=False
    for l in lines:
        if l.startswith('region:'):
            skip=True; out.append(new_region); continue
        if skip and l.startswith('membrane:'):
            skip=False
        if not skip: out.append(l)
    (d/'target_final.yaml').write_text(''.join(out))
    print(name,'contacts',len(contacts),'mapped',len(mapped),'skipped',len(skipped))
