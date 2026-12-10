#!/usr/bin/env python3

import json
import sys
import argparse
import csv
import re
import os
import requests
from pathlib import Path
import hashlib


### Perhaps a better long term solution is needed. Currently cannot pull from schema b/c as a base field any definition given is overwritten. As such, even if we specify a enum list, it'll be overwrite. As such we'll track the logic here but note will continously need to update.

default_data_types={
    "sequenceAlignment":[
        "Aligned Reads",
        "Aligned Reads Index",
    ],
    "sequenceExperiment":[
        "Raw Sequencing Reads"
    ],
    "variantCall":[
        "Single Nucleotide Variants (SNVs)",
        "Insertions and Deletions (InDels)",
        "Structural Variations (SVs)",
        "Copy Number Variations (CNVs)",
        "Variant Calls Index"
    ]
    # [
    #     "Quality Control Metrics",
    # ]
    # [
    #     "Gene Fusions",
    #     "Alternative Splicing",
    #     "Gene Expression Quantification",
    #     "Transcript Expression Quantification",
    #     "Single-Cell Expression Matrices",
    #     "Splicing Junctions",
    #     "Differential Expression Analysis"
    # ]
}

def calculate_md5(file_path):
    """Calculate MD5 checksum of a file."""
    hash_md5 = hashlib.md5()

    print("calculating MD5 for %s" % file_path)
    try:
        with open(file_path, 'rb') as f:
            for chunk in iter(lambda: f.read(4096), b''):
                hash_md5.update(chunk)
        return hash_md5.hexdigest()
    except Exception as e:
        print(f'ERROR: Failed to calculate MD5 for {file_path}: {e}', file=sys.stderr)
        return None


def calculate_filesize(file_path):
    """Calculate file size of a file."""
    return(os.path.getsize(file_path))


def verify_filesize(file_path,provided_filesize):
    """Verify file size of a file."""
    calculated_filesize=calculate_filesize(file_path)
    if calculated_filesize!=provided_filesize:
        print(f'ERROR: Mismatching filesize detected for {file_path}. Provided \'{str(provided_filesize)}\' vs Calculated \'{str(calculated_filesize)}\'', file=sys.stderr)
        sys.exit(1)

    return(provided_filesize)

def verify_md5sum(file_path,provided_md5):
    """Verify MD5 checksum of a file."""

    calculated_md5=calculate_md5(file_path)
    if calculated_md5!=provided_md5:
        print(f'ERROR: Mismatching MD5 detected for {file_path}. Provided \'{provided_md5}\' vs Calculated \'{calculated_md5}\'', file=sys.stderr)
        sys.exit(1)

    return(provided_md5)

def detect_delimiter(file_path):
    """Detect delimiter by examining the first few lines of the file"""
    try:
        with open(file_path, 'r', newline='', encoding='utf-8') as f:
            # Read first few lines to get a better sample
            lines = []
            for i, line in enumerate(f):
                if i >= 3:  # Check first 3 lines
                    break
                lines.append(line.strip())
            
            if not lines:
                return '\t'  # Default to tab
            
            # Count occurrences of common delimiters across all lines
            tab_count = sum(line.count('\t') for line in lines)
            comma_count = sum(line.count(',') for line in lines)
            
            # # Additional check: if file extension suggests format
            # file_ext = Path(file_path).suffix.lower()
            # if file_ext == '.csv':
            #     return ','
            # elif file_ext == '.tsv':
            #     return '\t'
            
            # If there are significantly more commas than tabs, likely CSV
            # If there are more tabs than commas, likely TSV
            # Use a small threshold to handle cases where there might be commas in quoted fields
            if comma_count > tab_count and comma_count > 0:
                return ','
            else:
                return '\t'
                
    except Exception:
        return '\t'  # Default to tab if detection fails

def read_metadata_file(file_path):
    """Read metadata file (TSV or CSV) and return list of dictionaries with headers as keys"""
    try:
        delimiter = detect_delimiter(file_path)
        file_type = "CSV" if delimiter == ',' else "TSV"
        
        with open(file_path, 'r', newline='', encoding='utf-8') as f:
            reader = csv.DictReader(f, delimiter=delimiter)
            data = list(reader)
            
        print(f"Successfully read {file_type} file {file_path} with {len(data)} rows")
        return data
        
    except Exception as e:
        print(f"Error reading metadata file {file_path}: {e}", file=sys.stderr)
        return []
def verify_datatype(file_name,data_type_array,approved_data_types,analysis_type):
    ### Sanity check, value present
    if data_type_array is None or data_type_array=='':
        print(f'ERROR: dataType value required in {file_name}.', file=sys.stderr)
        sys.exit(1)
    ### Sanity check, at least one value present
    if len(data_type_array.split("|"))<1:

        print(f'ERROR: Atleast one dataType expected in {file_name}.', file=sys.stderr)
        sys.exit(1)
    ### Sanity check, Analysis Type exists
    if analysis_type not in approved_data_types.keys():
        print(f'ERROR: Analysis type {analysis_type} is not supported.', file=sys.stderr)
        sys.exit(1)
    ### Check each value is approved
    for data_type in data_type_array.split("|"):
        if data_type not in approved_data_types[analysis_type]:
            return(None,f'ERROR: dataType \'{data_type}\' for file {file_name} is not an approved dataType for analysis_type \'{analysis_type}\'.')
            
    simplified_array=list(set(data_type_array.split("|")))
    simplified_array.sort()
    return("|".join(simplified_array),None)

def experiment_submitter_id_to_pcgl_ids(submitter_ids,clinical_url,study,token,skip_ids):
    """
    First query for categoryId followed by querying for PCGL ids using submitter IDs
    """

    headers = {
        "accept": "application/json",
        "Authorization": "Bearer %s" % token,
        "Content-Type": "application/json",
    }

    payload = {
        "op": "and",
        "content": [
            {
                "op": "in",
                "content": {
                    "fieldName": "submitter_experiment_id",
                    "value": submitter_ids,
                },
            }
        ],
    }
    study_url="%s/study/%s" % (clinical_url,study)
    pcgl_ids=[]
    if not skip_ids:
        try:
            study_response = requests.get(study_url)

            if study_response.status_code!=200:
                raise SystemExit(f"Server response {study_response.status_code}")
            if study_response.json()["categoryId"]==None:
                raise SystemExit(f"PCGL Study {study} does not have a categoryId yet")

            categoryId=study_response.json()["categoryId"]
        except:   
                raise SystemExit(f"Unable to fetch for PCGL Study {study} for PCGL ID query")

        query_url="%s/data/category/%s/organization/%s/query?entityName=experiment" % (clinical_url,categoryId,study)

        try:
            query_response = requests.post(query_url, headers=headers, json=payload)

            if query_response.status_code!=200:
                raise SystemExit(f"Unable to fetch PCGL ids for records {",".join(submitter_ids)} : {query_response.status_code}")
            
            for record in query_response.json()['records']:
                pcgl_ids.append(
                    record['data']['pcgl_experiment_id']
                )

            if len(pcgl_ids)!=len(submitter_ids):
                raise SystemExit(f"Experiment records length does not match returned PCGL Id for record. Submitter IDs: {",".join(submitter_ids)}")
            else:
                return(pcgl_ids)
        except:   
                raise SystemExit(f"Unable to fetch PCGL ids for record {",".join(submitter_ids)}%s")
    else:
        for count in range(0,len(submitter_ids)):
            pcgl_ids.append('MOCK_EXPERIMENT_ID_%s' % (count))

        return(pcgl_ids)


def retrieve_data_types(file_manager_url,analysis_type,default_data_types):

    if not file_manager_url:
        print(f'No URL to parse. Using defaults')
        return(default_data_types)

    #https://file-manager.submission.ingress.staging.k8s.pcgl.dev-sd4h.ca/schemas/variantCall?unrenderedOnly=false
    url="%s/schemas/%s?unrenderedOnly=false" % (file_manager_url,analysis_type)

    try:
        response=requests.get(url)
    except Exception as e:
        print(f'Unable to reach url : {url}')
        print(f'Using defaults')
        return(default_data_types)


    if response.status_code!=200:
        print(f'Unable to find analysis type : {analysis_type}')
        print(f'Using defaults')
        return(default_data_types) 


    try:
        if "schema" in response.json().keys():
            print(f'analysis type "{analysis_type}" found.')
        else:
            print(f'analysis type "{analysis_type}" not found.')
        if "dataType" in response.json()['schema']['properties'].keys():
            print(f'DataType property found in analysis type "{analysis_type}".')
        else:
            print(f'DataType property not found in analysis type "{analysis_type}".')
        return({analysis_type: response.json()['schema']['properties']['dataType']['enum']})
    except:
        print(f'Cannot find info to infer enums')
        print(f'Using defaults')
        return(default_data_types) 

def main():
    parser = argparse.ArgumentParser(description='Generate JSON payload from metadata files (TSV or CSV format)')
    parser.add_argument('--submitter-analysis-id', required=True, help='Submitter analysis ID')
    parser.add_argument('--analysis-type', required=True, help='Analysis type')
    parser.add_argument('--study-id', required=True, help='Study ID')
    parser.add_argument('--file-meta', required=True, help='Path to file metadata (TSV or CSV)')
    parser.add_argument('--analysis-meta', required=True, help='Path to analysis metadata (TSV or CSV)')
    parser.add_argument('--workflow-meta', help='Path to workflow metadata (TSV or CSV)')
    parser.add_argument('--data-files', nargs='*', help='Paths to data files')
    parser.add_argument('--output', '-o', required=True, help='Output JSON file path')
    parser.add_argument('--clinical_url', '-c', required=False, help='Clinical URL')
    parser.add_argument('--token', '-t', required=False, help='Token to fetch clinical data')
    parser.add_argument('--url', '-u', required=False,default=False, help='File manager URL to query')
    parser.add_argument('--skip-ids', '-s', required=False,default=False, help='For use on local mode, skips ID mapping',action='store_true')

    
    args = parser.parse_args()
    
    # Validate required metadata based on analysis type
    if args.analysis_type != "sequenceExperiment" and not args.workflow_meta:
        print(f"Error: workflow-meta is required for analysis type '{args.analysis_type}'", file=sys.stderr)
        sys.exit(1)
    
    # Read metadata files (TSV or CSV format)
    file_data = read_metadata_file(args.file_meta)
    if not file_data:
        print(f"Error: Could not read file metadata from {args.file_meta}", file=sys.stderr)
        sys.exit(1)
    
    analysis_data = read_metadata_file(args.analysis_meta)
    if not analysis_data:
        print(f"Error: Could not read analysis metadata from {args.analysis_meta}", file=sys.stderr)
        sys.exit(1)
    
    # Convert list of rows to single dict for analysis_meta (assuming single row)
    analysis_metadata = analysis_data[0] if analysis_data else {}
    
    workflow_metadata = None
    if args.workflow_meta:
        workflow_data = read_metadata_file(args.workflow_meta)
        if not workflow_data and args.analysis_type != "sequenceExperiment":
            print(f"Error: Could not read workflow metadata from {args.workflow_meta}", file=sys.stderr)
            sys.exit(1)
        # Convert list of rows to single dict for workflow_meta (assuming single row)
        workflow_metadata = workflow_data[0] if workflow_data else {}
    
    # Process files from file metadata (TSV or CSV format)
    files_info = []
    err_msg_array=[]

    approved_data_types = retrieve_data_types(args.url,args.analysis_type,default_data_types)
    for file_row in file_data:

        file_name=file_row.get("fileName", None)

        if file_row.get("fileName", None)!=None:
            file_name=re.findall(r'[^\\/]+$',file_row.get("fileName"))[0]

        file_path="%s/%s" % (os.getcwd(),file_name)

        if not os.path.exists(file_path):
            print(f"Error: File {file_path} is missing")
            sys.exit(1)

        data_type,err_msg=verify_datatype(file_name,file_row.get("dataType"),approved_data_types,args.analysis_type)
        file_info = {
            "fileName": file_name,
            "fileSize": verify_filesize(file_path,int(float(file_row.get("fileSize")))) if file_row.get("fileSize") else calculate_filesize(file_path),
            "dataType": data_type,
            "fileAccess": file_row.get("fileAccess", "controlled"),
            "fileMd5sum": verify_md5sum(file_path,file_row.get("fileMd5sum")) if file_row.get("fileMd5sum") else calculate_md5(file_path),
            "fileType": file_row.get("fileType", None)
        }

        if file_info['fileName']!=None:
            file_info['fileName']=re.findall(r'[^\\/]+$',file_info['fileName'])[0]

        files_info.append(file_info)

        if err_msg!=None:
            err_msg_array.append(err_msg)

    if len(err_msg_array)>0:
        for err_msg in err_msg_array:
            print(err_msg, file=sys.stderr)
        exit(1)
    
    # Create payload structure based on analysis type
    payload = {
        "analysisType": {
            "name": args.analysis_type
        },
        "studyId": args.study_id,
        "submitter_analysis_id": args.submitter_analysis_id,
        "files": files_info
    }
    
    # Add analysis metadata fields from TSV data
    if "data_category" in analysis_metadata:
        payload["data_category"] = analysis_metadata["data_category"]
    if "submitter_experiment_ids" in analysis_metadata:
        payload["submitter_experiment_ids"]=[]
        for submitter_id in analysis_metadata["submitter_experiment_ids"].split("|"):
            payload["submitter_experiment_ids"].append(submitter_id)
    
    # Add fields specific to analysis type
    if args.analysis_type == "sequenceExperiment":
        # For sequenceExperiment, only file_meta and analysis_meta are used
        pass  # Base payload is sufficient
        
    elif args.analysis_type == "sequenceAlignment":
        # Add genome_build and workflow for sequenceAlignment
        if "genome_build" in analysis_metadata:
            payload["genome_build"] = analysis_metadata["genome_build"]
        
        if workflow_metadata:
            payload["workflow"] = {
                "submitter_workflow_id": workflow_metadata.get("submitter_workflow_id", None),
                "workflow_name": workflow_metadata.get("workflow_name", None),
                "workflow_url": workflow_metadata.get("workflow_url", None),
                "workflow_version": workflow_metadata.get("workflow_version", None)
            }
            
    elif args.analysis_type == "variantCall":
        # Add genome_annotation, genome_build, variant fields and workflow for variantCall
        for field in ["genome_annotation", "genome_build", "variant_calling_strategy", "variant_class"]:
            if field in analysis_metadata:
                payload[field] = analysis_metadata[field] 
        
        if workflow_metadata:
            payload["workflow"] = {
                "submitter_workflow_id": workflow_metadata.get("submitter_workflow_id", None),
                "workflow_name": workflow_metadata.get("workflow_name", None),
                "workflow_url": workflow_metadata.get("workflow_url", None),
                "workflow_version": workflow_metadata.get("workflow_version", None)
            }

    # Add mapping for PCGL IDs based on submitter IDs
    payload['pcgl_experiment_ids']=experiment_submitter_id_to_pcgl_ids(
        payload["submitter_experiment_ids"],
        args.clinical_url,
        payload["studyId"],
        args.token,
        args.skip_ids
        )


    # Write payload to JSON file
    with open(args.output, "w") as f:
        json.dump(payload, f, indent=2)
    
    print(f"Generated payload: {args.output}")

if __name__ == "__main__":
    main()
