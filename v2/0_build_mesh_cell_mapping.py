
import xml.etree.ElementTree as ET
import json
import csv
import sys
import os

# Namespaces
NS = {
    'rdf': 'http://www.w3.org/1999/02/22-rdf-syntax-ns#',
    'rdfs': 'http://www.w3.org/2000/01/rdf-schema#',
    'owl': 'http://www.w3.org/2002/07/owl#',
    'oboInOwl': 'http://www.geneontology.org/formats/oboInOwl#'
}

def ns(tag, prefix):
    return f"{{{NS[prefix]}}}{tag}"

import xml.etree.ElementTree as ET
import json
import csv
import sys
import os

# Namespaces
NS = {
    'rdf': 'http://www.w3.org/1999/02/22-rdf-syntax-ns#',
    'rdfs': 'http://www.w3.org/2000/01/rdf-schema#',
    'owl': 'http://www.w3.org/2002/07/owl#',
    'oboInOwl': 'http://www.geneontology.org/formats/oboInOwl#'
}

def ns(tag, prefix):
    return f"{{{NS[prefix]}}}{tag}"

def parse_mesh_descriptors(xml_file):
    print(f"Parsing MeSH descriptors from {xml_file}...")
    mesh_entries = []
    
    context = ET.iterparse(xml_file, events=('end',))
    for event, elem in context:
        if elem.tag == 'DescriptorRecord':
            is_cell = False
            tree_numbers = []
            
            # Check Tree Numbers
            tree_list = elem.find('TreeNumberList')
            if tree_list is not None:
                for tree_num in tree_list.findall('TreeNumber'):
                    t_num = tree_num.text
                    if t_num.startswith('A11'):
                        is_cell = True
                        tree_numbers.append(t_num)
            
            if is_cell:
                ui = elem.find('DescriptorUI').text
                descriptor_name = elem.find('DescriptorName').find('String').text
                
                # Get all terms (synonyms)
                terms = set()
                # DescriptorName is already a term, but ensuring we get everything
                concept_list = elem.find('ConceptList')
                if concept_list is not None:
                    for concept in concept_list.findall('Concept'):
                        term_list = concept.find('TermList')
                        if term_list is not None:
                            for term in term_list.findall('Term'):
                                string_elem = term.find('String')
                                if string_elem is not None and string_elem.text:
                                    terms.add(string_elem.text)
                
                # Ensure descriptor name is in terms
                terms.add(descriptor_name)
                
                mesh_entries.append({
                    'ui': ui,
                    'name': descriptor_name,
                    'tree_numbers': tree_numbers,
                    'terms': list(terms)
                })
            
            elem.clear()
            
    print(f"Found {len(mesh_entries)} MeSH cell types (Category A11).")
    return mesh_entries

def parse_cell_ontology(owl_file):
    print(f"Parsing Cell Ontology from {owl_file}...")
    # Map normalized string -> list of CL objects
    cl_lookup = {} 
    # Map ID -> Label (for fast lookup of parents)
    id_lookup = {}
    
    context = ET.iterparse(owl_file, events=('end',))
    
    count = 0
    for event, elem in context:
        if elem.tag == ns('Class', 'owl'):
            about = elem.get(ns('about', 'rdf'))
            if about and 'CL_' in about:
                cl_id = about.split('/')[-1]
                
                # Get Label
                label_elem = elem.find(ns('label', 'rdfs'))
                primary_label = label_elem.text if (label_elem is not None and label_elem.text) else "Unknown"
                
                # Get Parents
                parents = []
                for sub in elem.findall(ns('subClassOf', 'rdfs')):
                    resource = sub.get(ns('resource', 'rdf'))
                    if resource and 'CL_' in resource:
                        parents.append(resource.split('/')[-1])
                
                # Collect all strings (label + synonyms)
                strings_to_index = set()
                strings_to_index.add(primary_label)
                
                # Synonyms
                for syn_tag in ['hasExactSynonym', 'hasRelatedSynonym', 'hasBroadSynonym', 'hasNarrowSynonym']:
                    for syn in elem.findall(ns(syn_tag, 'oboInOwl')):
                        if syn.text:
                            strings_to_index.add(syn.text)
                            
                # Index
                entry = {
                    'id': cl_id,
                    'label': primary_label,
                    'parents': parents
                }
                
                id_lookup[cl_id] = primary_label
                
                for s in strings_to_index:
                    norm = s.lower().strip()
                    if norm not in cl_lookup:
                        cl_lookup[norm] = []
                    cl_lookup[norm].append(entry)
                
                count += 1
            elem.clear()
            
    print(f"Found {count} classes in Cell Ontology. Indexed {len(cl_lookup)} unique terms.")
    return cl_lookup, id_lookup


def generate_report(mesh_entries, cl_lookup, id_lookup, output_file, csv_output_file=None):
    print("Intersecting and generating report...")
    
    intersection = []
    matched_mesh_uis = set()
    
    for m_entry in mesh_entries:
        match_found = False
        potential_matches = []
        
        # Check all MeSH terms against CL lookup
        for term in m_entry['terms']:
            norm = term.lower().strip()
            if norm in cl_lookup:
                for cl_match in cl_lookup[norm]:
                    potential_matches.append({
                        'mesh_term_matched': term,
                        'cl_data': cl_match
                    })
        
        # Deduplicate matches by CL ID
        seen_cl_ids = set()
        unique_matches = []
        for pm in potential_matches:
            if pm['cl_data']['id'] not in seen_cl_ids:
                seen_cl_ids.add(pm['cl_data']['id'])
                unique_matches.append(pm)
        
        if unique_matches:
            matched_mesh_uis.add(m_entry['ui'])
            for match in unique_matches:
                 # Resolve parents
                 parent_strs = []
                 for pid in match['cl_data']['parents']:
                     p_label = id_lookup.get(pid, "Unknown")
                     parent_strs.append(f"{p_label} ({pid})")
                 
                 intersection.append({
                    'mesh_name': m_entry['name'],
                    'mesh_ui': m_entry['ui'],
                    'mesh_trees': m_entry['tree_numbers'],
                    'matched_term': match['mesh_term_matched'],
                    'cl_id': match['cl_data']['id'],
                    'cl_label': match['cl_data']['label'],
                    'cl_parents': parent_strs
                })

    print(f"Matched {len(matched_mesh_uis)} unique MeSH descriptors.")
    print(f"Total rows in report: {len(intersection)}")
    
    # Sort by MeSH Name
    intersection.sort(key=lambda x: (x['mesh_name'], x['cl_id']))
    
    # Write Markdown
    with open(output_file, 'w') as f:
        f.write("# MeSH and Cell Ontology Intersection Report\n\n")
        f.write(f"**Total Matched MeSH Cell Types:** {len(matched_mesh_uis)}\n")
        f.write(f"**Total Intersection Pairs:** {len(intersection)}\n\n")
        f.write("| MeSH Name | MeSH ID | MeSH Tree | Matched Term | CL Label | CL ID | CL Parents |\n")
        f.write("|---|---|---|---|---|---|---|\n")
        
        for item in intersection:
            mesh_trees = ", ".join(item['mesh_trees'])
            cl_parents = ", ".join(item['cl_parents'])
            f.write(f"| {item['mesh_name']} | {item['mesh_ui']} | {mesh_trees} | {item['matched_term']} | {item['cl_label']} | {item['cl_id']} | {cl_parents} |\n")
            
    print(f"Markdown report saved to {output_file}")

    # Write CSV
    if csv_output_file:
        with open(csv_output_file, 'w', newline='', encoding='utf-8') as f:
            writer = csv.writer(f)
            writer.writerow(["MeSH Name", "MeSH ID", "MeSH Tree", "Matched Term", "CL Label", "CL ID", "CL Parents"])
            
            for item in intersection:
                mesh_trees = "; ".join(item['mesh_trees'])
                cl_parents = "; ".join(item['cl_parents'])
                writer.writerow([
                    item['mesh_name'],
                    item['mesh_ui'],
                    mesh_trees,
                    item['matched_term'],
                    item['cl_label'],
                    item['cl_id'],
                    cl_parents
                ])
        print(f"CSV report saved to {csv_output_file}")


if __name__ == "__main__":
    mesh_xml = "desc2026.xml"
    cl_owl = "cl.owl"
    report_file = "MeSH_CL_Comparison_Report.md"
    csv_file = "MeSH_CL_Comparison_Report.csv"
    
    if not os.path.exists(mesh_xml):
        print(f"Error: {mesh_xml} not found.")
        sys.exit(1)
        
    if not os.path.exists(cl_owl):
        print(f"Error: {cl_owl} not found.")
        sys.exit(1)
        
    mesh_entries = parse_mesh_descriptors(mesh_xml)
    cl_lookup, id_lookup = parse_cell_ontology(cl_owl)
    generate_report(mesh_entries, cl_lookup, id_lookup, report_file, csv_file)

