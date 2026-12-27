#pragma once

#include <boost/property_tree/ptree.hpp>
#include <map>
#include <memory>
#include <string>
#include <variant>

#include "core/Assignment.h"
#include "core/customizer/ParameterSet.h"
#include "json/json.hpp"

/*!
   Values requested from outside for the parameters a design declares.

   Frontends without a customizer panel (command line, WebAssembly) fill this
   before a design runs. The type and the limits of a parameter are only known
   once the design declares it, so a value is checked at that moment, using the
   same rules as the customizer panel. Names the design never declares are
   ignored.
 */
class ParameterOverrides
{
public:
  [[nodiscard]] bool empty() const { return values.empty(); }
  void clear() { values.clear(); }

  /*! Use the values of a parameter set, as stored by the customizer panel. */
  void setValues(const ParameterSet& set);

  /*! Use a plain JSON object, e.g. {"width": 80, "size": [1, 2, 3]}.
     Returns false and keeps the current values if the text is not a JSON object. */
  bool setValues(const std::string& jsonObject);

  /*! Returns the expression to use instead of the declared default, or nullptr
     if there is no usable value for this parameter. */
  [[nodiscard]] std::shared_ptr<Expression> valueFor(const Assignment& declaration) const;

private:
  // A parameter set stores every value as text; JSON values keep their type.
  std::map<std::string, std::variant<boost::property_tree::ptree, nlohmann::json>> values;
};

/*! Drop repeated declarations of a name and keep the last one of each. */
AssignmentList uniqueDeclarations(const AssignmentList& declarations);

/*!
   Describe declared parameters as JSON, using the field names of the .param
   export, plus "value" for the value in effect.
 */
nlohmann::json describeParameters(const AssignmentList& declarations,
                                  const ParameterOverrides& overrides);
