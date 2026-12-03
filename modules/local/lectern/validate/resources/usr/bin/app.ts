#!/usr/bin/env node
//  Copyright (c) 2019, Ontario Institute for Cancer Research (OICR).

//  This program is free software: you can redistribute it and/or modify
//  it under the terms of the GNU Affero General Public License as published
//  by the Free Software Foundation, either version 3 of the License, or
//  (at your option) any later version.

//  This program is distributed in the hope that it will be useful,
//  but WITHOUT ANY WARRANTY; without even the implied warranty of
//  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//  GNU Affero General Public License for more details.

//  You should have received a copy of the GNU Affero General Public License
//  along with this program. If not, see <https://www.gnu.org/licenses/>.

//  Author:Edmund Su <edmund.su@oicr.on.ca>
//     Linda Xiang <linda.xiang@oicr.on.ca>

import * as lectern from '@overture-stack/lectern-client';
import csvParser from 'csv-parser';
import fs from 'fs';
import path from 'path';
import minimist from 'minimist';
import { Dictionary } from "@overture-stack/lectern-dictionary";

//node app.ts 
// --url https://dictionary-manager.submission.genomelibrary.ca 
// --directory . --study PCGLST0002

//Declare user defined variables
interface Args {
  dictionary: string;
  tsv : Array<string>;
  molecular : boolean;
}

const args = minimist<Args>(process.argv.slice(2), {
  boolean: ['molecular'],
  string: ['dictionary', 'tsv'],
  default: {
    molecular: false,
    tsv: [],
  }
});

const { dictionary, tsv, molecular} = args;
// If not part of molecular workflow, do not suppress participant foreign key check
const remove_participant = molecular ?? false;
// Read TSV files as an array
const tsvFiles: string[] = Array.isArray(tsv) ? tsv : tsv ? [tsv] : [];

//Error out if these keys are not supplied
if (!dictionary) {
  console.error('Error: missing required arguments');
  console.error('Usage: ts app.ts --url https://dictionary-manager.submission.genomelibrary.ca --study \'PCTLST000000 custom schema\' --version 1.1 --tsv tsv1.tsv tsv2.tsv tsv3.tsv');
  process.exit(1);
}

if (tsvFiles.length === 0){
  console.log('No Files To Check');
  process.exit(0)
}

// Describes how a single field should be interpreted when read from a TSV
interface FieldDef {
  valueType: string;
  isArray?: boolean;
  delimiter?: string;
}

// entity/file name -> field name -> field definition
type SchemaFieldMap = Record<string, Record<string, FieldDef>>;

interface Dictionary {
  name?: string;
  version?: string;
  schemas: any[];
  [key: string]: unknown;
}

const buildSchemaFieldMap = (dictionary: Dictionary): SchemaFieldMap => {
  const schemaMap: SchemaFieldMap = {};

  for (const schema of dictionary.schemas) {
    const fieldMap: Record<string, FieldDef> = {};
    for (const field of schema.fields) {
      fieldMap[field.name] = {
        valueType: field.valueType,
        isArray: field.isArray,
        delimiter: field.delimiter,
      };
    }
    schemaMap[schema.name] = fieldMap;
  }

  return schemaMap;
};

// Coerce a single raw TSV string value into the type declared in the dictionary for that field.
// If the field isn't in the dictionary (unknown column), leave it untouched as a string.
const coerceValue = (raw: string, fieldDef?: FieldDef): unknown => {
  if (!fieldDef) {
    return raw;
  }

  const parseScalar = (value: string): unknown => {
    switch (fieldDef.valueType) {
      case 'integer': {
        const parsed = parseInt(value, 10);
        return isNaN(parsed) ? value : parsed;
      }
      case 'number': {
        const parsed = Number(value);
        return value.trim() !== '' && !isNaN(parsed) ? parsed : value;
      }
      case 'boolean': {
        if (value.toLowerCase() === 'true') return true;
        if (value.toLowerCase() === 'false') return false;
        return value;
      }
      case 'string':
      default:
        return value;
    }
  };

  if (fieldDef.isArray) {
    const delimiter = fieldDef.delimiter ?? '|';
    return raw
      .split(delimiter)
      .map((part) => part.trim())
      .filter((part) => part !== '')
      .map(parseScalar);
  }

  return parseScalar(raw);
};

//Read TSVs from filePath, removing null values, and coercing values per the dictionary's field datatypes
const readTSV = (file: string, fieldMap: Record<string, FieldDef>): Promise<object[]> =>
  new Promise((resolve, reject) => {
    const records: object[] = [];
    fs.createReadStream(file)
      .pipe(csvParser({ separator: '\t' }))
      .on('data', (row) => {
        const filtered = Object.fromEntries(
          Object.entries(row)
            .filter(([_, v]) => v !== '' && v !== null && v !== undefined)
            .map(([k, v]) => [k, coerceValue(String(v), fieldMap[k])])
        );
        records.push(filtered);
      })
      .on('end', () => resolve(records))
      .on('error', reject);
  });

// Iterate through list and read TSVs saving to object name, typing each column per its schema definition
const loadAllTSVs = async (
  files: string[],
  schemaFieldMap: SchemaFieldMap
): Promise<Record<string, object[]>> => {
  const result: Record<string, object[]> = {};

  await Promise.all(
    files.map(async (file) => {
      const name = path.basename(file, '.tsv');
      result[name] = await readTSV(file, schemaFieldMap[name] ?? {});
    })
  );

  return result;
};

// Remove submitter_participant_id foreign key restriction
const removeParticipantRestrictions = (dictionary: Dictionary): Dictionary => ({
  ...dictionary,
  schemas: dictionary.schemas.map((schema) => {
    const filteredForeignKeys = (schema.restrictions?.foreignKey ?? []).filter(
      (fk: any) =>
        fk.schema !== 'participant' &&
        !fk.mappings.some(
          (m: any) => m.local === 'submitter_participant_id' || m.foreign === 'submitter_participant_id'
        )
    );

    return {
      ...schema,
      restrictions: {
        ...schema.restrictions,
        foreignKey: filteredForeignKeys,
      },
    };
  }),
});

// //Look for existence of dictionary
// const filteredByNameDictionariesResult = await lectern.rest.listDictionaries(url, { name: dictionary });

// //If dictionary does not exist, exit
// if (filteredByNameDictionariesResult.data.length===0){
//   console.error("Dictionary '"+dictionary+"' was not found");
//   process.exit(1);
// }

// //Using latest version if version is not specified
// let dictionaryVersion : string
// if (!version){
//   dictionaryVersion = filteredByNameDictionariesResult.data[filteredByNameDictionariesResult.data.length-1].version;
// } else {
//   dictionaryVersion = version
// }
const loadDictionary = (filePath: string): Dictionary => {
  let raw: any;
  try {
    raw = JSON.parse(fs.readFileSync(filePath, 'utf-8'));
  } catch (err) {
    console.error(`Error: could not read dictionary file '${filePath}': ${(err as Error).message}`);
    process.exit(1);
  }

  // Accept either a bare dictionary or an API-style { data: {...} } wrapper
  const candidate = raw?.schemas ? raw : raw?.data;

  const result = Dictionary.safeParse(candidate);
  if (!result.success) {
    console.error(`Error: '${filePath}' is not a valid Lectern dictionary`);
    console.error(JSON.stringify(result.error.issues, null, 2));
    process.exit(1);
  }

  return result.data;
};

//Return dictionary schema
//console.log("Using "+dictionary+" "+ dictionaryVersion)
const pcglDictionary = loadDictionary(dictionary);
// const pcglDictionary = await lectern.rest.getDictionary(url, {
//     name: dictionary,
//     version: dictionaryVersion,
// });

//Build a schema-name -> field-datatype map from the dictionary, then load TSV data typed accordingly
const schemaFieldMap = buildSchemaFieldMap(pcglDictionary);
const data = await loadAllTSVs(tsvFiles, schemaFieldMap);

// If molecular suppress submitter participant ID restriction
const updated_dictionary: Dictionary = remove_participant
  ? removeParticipantRestrictions(pcglDictionary)
  : pcglDictionary;

//Validate data through schema
//console.log(pcglDictionary)
const processingResult = lectern.validate.validateDictionary(data, updated_dictionary);
console.log(processingResult)
//Return errors if detected
if (processingResult.valid){
    //console.log("Validation Successful!")
    process.exit(0)
} else {
    for (const detail in processingResult.details){
      console.error(
        JSON.stringify(
          {
             "error": processingResult.details[detail]['reason'],
             "schemaName": processingResult.details[detail]['schemaName']
          }
        )
      )

        for (const record in processingResult.details[detail].invalidRecords){

            for (const errorRecord in processingResult.details[detail].invalidRecords[record].recordErrors){
              console.error(
                  JSON.stringify(
                      {
                          index: processingResult.details[detail].invalidRecords[record].recordIndex,
                          errors: processingResult.details[detail].invalidRecords[record].recordErrors[errorRecord].errors,
                          reason: processingResult.details[detail].invalidRecords[record].recordErrors[errorRecord].reason,
                          fieldName: processingResult.details[detail].invalidRecords[record].recordErrors[errorRecord].fieldName,
                          fieldValue: processingResult.details[detail].invalidRecords[record].recordErrors[errorRecord].fieldValue,
                      },
                      null,
                      2
                  )
              );
            }
        }
    }
    console.log("Validation Failed!")
    process.exit(1);
}
