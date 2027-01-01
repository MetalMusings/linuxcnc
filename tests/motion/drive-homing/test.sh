#!/bin/bash
set -e
linuxcnc -r gantry.ini
linuxcnc -r apart.ini
