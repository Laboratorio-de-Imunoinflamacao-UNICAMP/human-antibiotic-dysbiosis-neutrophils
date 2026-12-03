#!/bin/bash

export NXF_VER=24.10.4

nextflow run nf-core/ampliseq \
	-params-file params.yaml \
	-profile docker \
	-r 2.12.0 \
	-resume
