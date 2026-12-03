SELECT t.chembl_id AS target_id, t.pref_name AS target, a.chembl_id AS assay, a.description, a.bao_format,
              d.chembl_id AS document, d.doi, d.pubmed_id, d.year, d.title, v.activity_id AS activity_id,
              v.standard_type AS endpoint, v.standard_relation AS rel, v.standard_value AS nm, 
              m.chembl_id AS molecule, p.chembl_id AS parent, s.canonical_smiles AS smiles,
              s.standard_inchi_key AS parent_key
       FROM target_dictionary t JOIN assays a ON a.tid=t.tid JOIN docs d ON d.doc_id=a.doc_id
       JOIN activities v ON v.assay_id=a.assay_id JOIN molecule_dictionary m ON m.molregno=v.molregno
       JOIN molecule_hierarchy h ON h.molregno=m.molregno JOIN molecule_dictionary p ON p.molregno=h.parent_molregno
       JOIN compound_structures s ON s.molregno=p.molregno
       WHERE t.chembl_id=? AND t.target_type='SINGLE PROTEIN' AND t.tax_id=9606 AND a.confidence_score=9
       AND a.assay_type='B' AND a.relationship_type='D' AND a.variant_id IS NULL
       AND (a.assay_tax_id=9606 OR a.assay_tax_id IS NULL)
       AND a.src_id=1 AND d.doi IS NOT NULL AND v.standard_type='Ki' AND v.standard_units='nM'
       AND v.standard_relation IN ('=','>','>=','<','<=') AND v.standard_flag=1 AND v.standard_value>0
       AND v.data_validity_comment IS NULL AND COALESCE(v.potential_duplicate,0)=0
       AND s.canonical_smiles IS NOT NULL ORDER BY a.chembl_id,v.activity_id
