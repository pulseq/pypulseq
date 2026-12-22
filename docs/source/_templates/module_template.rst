{{ fullname | escape | underline }}

.. automodule:: {{ fullname }}

   {% set module_attributes = attributes | select('in', defined_members.get(fullname, [])) | list %}
   {% set module_functions = functions | select('in', defined_members.get(fullname, [])) | list %}
   {% set module_classes = classes | select('in', defined_members.get(fullname, [])) | list %}
   {% set module_exceptions = exceptions | select('in', defined_members.get(fullname, [])) | list %}

   {% block attributes %}
   {% if module_attributes %}
   .. rubric:: Module Attributes

   .. autosummary::
      :toctree:
   {% for item in module_attributes %}
      {{ item }}
   {%- endfor %}
   {% endif %}
   {% endblock %}

   {% block functions %}
   {% if module_functions %}
   .. rubric:: Functions

   .. autosummary::
      :toctree:
   {% for item in module_functions %}
      {{ item }}
   {%- endfor %}
   {% endif %}
   {% endblock %}

   {% block classes %}
   {% if module_classes %}
   .. rubric:: Classes

   .. autosummary::
      :toctree:
      :template: class_template.rst
   {% for item in module_classes %}
      {{ item }}
   {%- endfor %}
   {% endif %}
   {% endblock %}

   {% block exceptions %}
   {% if module_exceptions %}
   .. rubric:: Exceptions

   .. autosummary::
      :toctree:
   {% for item in module_exceptions %}
      {{ item }}
   {%- endfor %}
   {% endif %}
   {% endblock %}

{% block modules %}
{% if modules %}
.. rubric:: Modules

.. autosummary::
   :toctree:
   :template: module_template.rst
   :recursive:
{% for item in modules %}
   {{ item }}
{%- endfor %}
{% endif %}
{% endblock %}
