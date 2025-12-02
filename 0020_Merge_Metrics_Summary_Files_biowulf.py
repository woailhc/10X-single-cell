#!/bin/python3
# Date : 20230823
# Aggregate Files

import re
import sys
import os
import pandas as pd
import numpy as np
import time

from collections import defaultdict

from datetime import datetime

###################################################################################################################################################
###################################################################################################################################################
### References Used                                                                                                                             ###
###                                                                                                                                             ###
### Use Python to combine multiple Excel files into one master spreadsheet                                                                      ###
### https://pythoninoffice.com/use-python-to-combine-multiple-excel-files/                                                                      ###
###                                                                                                                                             ###
###                                                                                                                                             ###
### Combine Multiple Excel Worksheets Into a Single Pandas Dataframe                                                                            ###
### https://www.geeksforgeeks.org/combine-multiple-excel-worksheets-into-a-single-pandas-dataframe/                                             ###
###                                                                                                                                             ###
###                                                                                                                                             ###
### How to change the datetime format in pandas
### https://stackoverflow.com/questions/38067704/how-to-change-the-datetime-format-in-pandas
###                                                                                                                                             ###
###
### Python strftime - date without leading 0?
### https://stackoverflow.com/questions/904928/python-strftime-date-without-leading-0
###                                                                                                                                             ###
###################################################################################################################################################
###################################################################################################################################################

Input_Data_Path = "/data/wuw5/G002_run0025"

current_version = "ver_0020"

now = datetime.now()

current_DateAndTime = now.strftime("%Y%m%d_%H%M%S")

################################################
################################################
###  Get Subdirectories Non-recursively list ###
subDirsPaths_list = list()

### Get list of subdirectories Non-Recursively at the given input path location
for file in os.listdir(Input_Data_Path):
	each_FileOrSubDir = os.path.join(Input_Data_Path, file)

	## Check if each_FileOrSubDir is a directory or not
	if os.path.isdir(each_FileOrSubDir):
		subDirsPaths_list.append(each_FileOrSubDir)
###                                          ###
################################################
################################################

subDirsPaths_VDJorCSOorGEX_list = list()

for each_subDirPath in subDirsPaths_list:
	if each_subDirPath.endswith("_VDJ") or each_subDirPath.endswith("_CSO") or each_subDirPath.endswith("_GEX"):
		subDirsPaths_VDJorCSOorGEX_list.append(each_subDirPath)

CSO_df = pd.DataFrame()
VDJ_df = pd.DataFrame()
GEX_df = pd.DataFrame()

current_df = pd.DataFrame()

current_MetricsSummary_CSV_file = ''

for each_VDJorCSOorGEX_subdirPath in subDirsPaths_VDJorCSOorGEX_list:
	del current_MetricsSummary_CSV_file
	current_MetricsSummary_CSV_file = None
	current_MetricsSummary_CSV_file = ''

	current_MetricsSummary_CSV_file = each_VDJorCSOorGEX_subdirPath +'/'+ 'outs' +'/'+ 'metrics_summary.csv'

	if os.path.isfile(current_MetricsSummary_CSV_file):

		###print("Current file is : " + current_MetricsSummary_CSV_file)

		del current_df
		current_df = None
		current_df = pd.DataFrame()

		### Read the csv file into a dictioanry
		### Insert the complete filenameAndPath into the dataframe at 1st column position i.e. python's 0th position
		current_df = pd.read_csv(current_MetricsSummary_CSV_file)
		current_df.insert(0, 'Original_FilePath', current_MetricsSummary_CSV_file)

		### Check for the presence of "_CSO" substring in the entire pathname of the file
		if "_CSO" in current_MetricsSummary_CSV_file:
			CSO_df = pd.concat([CSO_df, current_df], axis=0)

		elif "_VDJ" in current_MetricsSummary_CSV_file:
			VDJ_df = pd.concat([VDJ_df, current_df], axis=0)
		elif "_GEX" in current_MetricsSummary_CSV_file:
			GEX_df = pd.concat([GEX_df, current_df], axis=0)



CSO_df.to_csv('CSO_Merged_File_' +str(current_DateAndTime)+ '.csv', index=False)

VDJ_df.to_csv('VDJ_Merged_File_' +str(current_DateAndTime)+ '.csv', index=False)

GEX_df.to_csv('GEX_Merged_File_' +str(current_DateAndTime)+ '.csv', index=False)
