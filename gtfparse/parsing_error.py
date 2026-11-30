# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Exception type raised for malformed or empty GTF inputs."""


class ParsingError(Exception):
    """Raised when GTF input is empty or malformed.

    For example, a non-comment line without exactly nine tab-separated fields,
    or a fixed column (such as ``start``) whose value can't be converted to the
    column's type.
    """
