-- github #3687 : crash on bogus fmcs input
select fmcs(m::text) from pgmol where m@>'c1ncccc1';
select fmcs(m) from pgmol where m@>'c1ncccc1';

-- github #3687 : crash on bogus fmcs input
select fmcs('q');
select fmcs('p');
select fmcs('C1CC');
set search_path = pg_catalog;
select public.mol_from_smiles('CCO'::text), public.fmcs_smiles('CC CC'::text);
select public.fmcs_smiles('CCO CCN'::text), public.fmcs_smiles('CCO CCN'::text, '{"AtomCompare": "Any"}'::text);
reset search_path;
