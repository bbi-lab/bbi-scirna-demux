#!/bin/bash

lfil='samplesheet01.csv samplesheet02.csv samplesheet03.csv samplesheet04.csv samplesheet05.csv samplesheet06.csv samplesheet07.csv samplesheet08.csv samplesheet09.csv samplesheet10.csv samplesheet100.csv samplesheet11.csv samplesheet110.csv samplesheet111.csv samplesheet112.csv samplesheet113.csv samplesheet114.csv samplesheet115.csv samplesheet116.csv samplesheet117.csv samplesheet118.csv samplesheet12.csv samplesheet120.csv samplesheet121.csv samplesheet122.csv samplesheet123.csv samplesheet13.csv samplesheet14.csv samplesheet15.csv samplesheet16.csv samplesheet17.csv samplesheet18.csv samplesheet19.csv samplesheet20.csv samplesheet200.csv samplesheet201.csv samplesheet21.csv samplesheet22.csv samplesheet23.csv samplesheet24.csv samplesheet25.csv samplesheet26.csv samplesheet27.csv samplesheet28.csv samplesheet29_1.csv samplesheet29.csv samplesheet30.csv samplesheet31.csv samplesheet32.csv samplesheet33.csv samplesheet34.csv samplesheet35.csv samplesheet36.csv samplesheet37.csv samplesheet38.csv samplesheet39.csv samplesheet40.csv samplesheet41.csv samplesheet42_1.csv samplesheet42.csv samplesheet43.csv samplesheet44.csv samplesheet45.csv samplesheet46.csv samplesheet47.csv samplesheet48.csv samplesheet49.csv samplesheet50.csv samplesheet51.csv samplesheet52.csv samplesheet53.csv samplesheet54.csv samplesheet55.csv samplesheet56.csv samplesheet57.csv samplesheet58.csv samplesheet59.csv samplesheet60.csv samplesheet61.csv samplesheet62.csv samplesheet63.csv samplesheet64.csv samplesheet65.csv samplesheet66.csv samplesheet67.csv samplesheet68.csv samplesheet69.csv samplesheet70.csv samplesheet71.csv samplesheet72.csv samplesheet73.csv samplesheet74.csv samplesheet75.csv samplesheet76.csv samplesheet77.csv samplesheet78.csv samplesheet79.csv samplesheet80.csv samplesheet81.csv samplesheet82.csv samplesheet83.csv samplesheet84.csv samplesheet85.csv samplesheet86.csv samplesheet87.csv samplesheet88_1.csv samplesheet88.csv samplesheet89_1.csv samplesheet89.csv samplesheet90.csv samplesheet91.csv samplesheet92.csv samplesheet93.csv samplesheet94.csv samplesheet95.csv samplesheet96.csv samplesheet97.csv samplesheet98.csv samplesheetxxx.csv samplesheetyyy.csv'


for fil in $lfil
do
  out_fil=`echo $fil | sed 's/csv/json/'`
  out_path="test_jsons/$out_fil"
  ../scirna_samplesheet.py -i $fil -o $out_path -n 4
#  echo "$fil  to  $out_path"
done
