#!/bin/bash

nfs4_setfacl -a A:g:lieber_shlevkov@cm.cluster:RX /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100
nfs4_setfacl -a A:g:lieber_shlevkov@cm.cluster:RX /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/
nfs4_setfacl -a A:g:lieber_shlevkov@cm.cluster:RX /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data
nfs4_setfacl -a A:g:lieber_shlevkov@cm.cluster:RX /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/images

find /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/images -user ${USER} -type d -exec nfs4_setfacl -a "A:g:lieber_shlevkov@cm.cluster:RX" {} \;

nfs4_setfacl -a A:gfdi:lieber_shlevkov@cm.cluster:RX /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100
nfs4_setfacl -a A:gfdi:lieber_shlevkov@cm.cluster:RX /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/
nfs4_setfacl -a A:gfdi:lieber_shlevkov@cm.cluster:RX /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data
nfs4_setfacl -a A:gfdi:lieber_shlevkov@cm.cluster:RX /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/images

find /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/images -user ${USER} -type d -exec nfs4_setfacl -a "A:gfdi:lieber_shlevkov@cm.cluster:RX" {} \;



