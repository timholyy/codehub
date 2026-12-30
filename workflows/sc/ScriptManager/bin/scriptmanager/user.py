from .utils import *
import getpass, logging

PRIVILEGE={
    "root":{
        "add user":{"normal": True, "admin": True, "root": False},
        "remove user":{"self":False, "normal": True, "admin": True, "root": False},
        "change status":{"self":False, "normal": True, "admin": True, "root": False },
        "rename user":{"self":False, "normal": True, "admin": True, "root": False },

        "add category":False,
        "remove category": False,
        "rename category": False,

        "add script": False,
        "remove script": {"self":False, "normal": False, "admin": False, "root": False},
        "remove all versions": False,
        "rename script": False,

        "add server": False,
        "rename server": False,
        "remove server": False,
        "set curServer": False,
    },
    "admin":{
        "add user":{"normal": True, "admin": False, "root": False},
        "remove user":{"self": True, "normal": True, "admin": False, "root": False},
        "change status":{"self": False, "normal": False, "admin": False, "root": False},
        "rename user":{"self": True, "normal": True, "admin": False, "root": False},

        "add category":True,
        "remove category": True,
        "rename category": True,

        "add script": True,
        "remove script": {"self":True, "normal": True, "admin": False, "root": False},
        "remove all versions": True,
        "rename script": True,

        "add server": True,
        "rename server": True,
        "remove server": True,
        "set curServer": True,
    },
    "normal":{
        "add user":{"normal": False, "admin": False, "root": False},
        "remove user":{"self": True, "normal": False, "admin": False, "root": False },
        "change status":{"self": False, "normal": False, "admin": False, "root": False},
        "rename user":{"self": True, "normal": False, "admin": False, "root": False},

        "add category" : False,
        "remove category" : False,
        "rename category" : False,

        "add script": True,
        "remove script": {"self":True, "normal": False, "admin": False, "root": False},
        "remove all versions": False,
        "rename script": False,

        "add server": False,
        "rename server": False,
        "remove server": False,
        "set curServer": False,
    }
}

DEFAULT_PASSWORD="123456"

#userLogger is the child of ScriptManager logger
userLogger = logging.getLogger("ScriptManager.user")

class User(object) :
    """Class for user that use ScriptManager."""
    def __init__(self, cfg, name='') :
        self.cfg = cfg
        self.name = name
        self.password = cfg["password"]
        self.status = cfg["status"]
        self.privilege = PRIVILEGE[self.status]

    def __eq__(self, other) :
        return self.name == other.name

    def __str__(self) :
        return "User: %s (status: %s)" % (self.name, self.status )

    def changeStatus(self, newStatus):
        """change self's status."""
        if newStatus not in PRIVILEGE: raise Exception("The status is not defined in ScriptManager!")
        if self.status == newStatus : raise Exception("The new status is same as the old one!")
        self.status = newStatus
        self.cfg["status"] = newStatus

    def changePassword(self, newPassword):
        """change an user's status."""
        self.password = newPassword
        self.cfg["password"] = newPassword

    def rename(self, newName) :
        """rename self."""
        self.name = newName

    def validatePassword(self) :
        """validate self's password. """
        count        = 0
        passValidate = False
        while count < 3:
            password = getpass.getpass('input your password: ')

            if password == self.password :
                passValidate = True
                break
            else:
                print("Wrong password, please retry")

            count += 1
        if not passValidate: raise Exception("Password wrong 3 times!")

    def _validatePrivilege(self, privilege, obj=None) :
        """validate self's privilege. """
        if privilege not in self.privilege:
            raise Exception("ScriptManager doesn't set this privilege '%s'!" %( privilege))

        if isinstance(self.privilege[privilege], dict):
            if not obj:
                raise Exception("The object user to validate privilege '%s' of user '%s' is not offered!" %(privilege, self.name))

            status = 'self' if 'self' in self.privilege[privilege] and self == obj else obj.status
            return self.privilege[privilege][status]

        else:
            return self.privilege[privilege]

    def validatePrivilege(self, privilege, obj=None, satisfyAll=False, errExit=True):
        """validate an self's privilege. 
           privilege can be a list or a tuple or a string.
           obj is a user object.
           if privilege is a list or tuple, and satisfyAll =True,
           the user should have all privileges in list/tuple,
           otherwise user has only one privilege in list/tuple is ok.
        """
        if isinstance(privilege, (list, tuple)):
            for p in privilege:
                r = self._validatePrivilege(self, p, obj)
                if satisfyAll and not r: break
                if not satisfyAll and r: break
        else:
            r = self._validatePrivilege(privilege, obj)

        if r:
            return self
        elif errExit:
            raise Exception("%s doesnt' have the privilege '%s'%s!" %(self.name, 
                                         ', '.join(privilege) if isinstance(privilege, (list, tuple)) else privilege, 
                                         ' for ' + obj.status if obj else ''))
        else:
            return False

class Users(object) :
    """Class for users that use ScriptManager."""
    def __init__(self) :
        self.cfgPath = os.path.join(CFG_DIR, 'users.json')
        self.cfg = parseJson(self.cfgPath)
        self.users={}

        for username in self.cfg :
            self.users[username] = User(self.cfg[username], username)
    
    def addUser(self, username, password, status) :
        """Add an user. Admin can add normal user, root can add both normal user and admin."""
        if username in self.users:
            raise Exception("%s is already a ScriptManager user!" %(username))

        if not password: password = DEFAULT_PASSWORD
        if status not in PRIVILEGE: raise Exception("This status is not definded in ScriptManager!")

        #judge if the operator has the privilege to add
        newUser = User({"password": password, "status": status}, username)
        operator = self.validatePrivilege("add user", newUser)

        #add user
        self.users[username] = newUser
        self.cfg[username] = newUser.cfg
        self.updateCfg()

        userLogger.info('%s add a new %s user %s.' %(operator.name, status, newUser.name))


    def changeStatus(self, username, status):    
        """change status of an user."""
        user = self.getUser(username)
        operator = self.validatePrivilege("change status", user)
        if user.status == "admin": userLogger.warning(username + " is an admin!")

        userLogger.info('%s changes %s\'s status from %s to %s.' %(operator.name, username, user.status, status))
        user.changeStatus(status)
        self.updateCfg()

    def changePassword(self, username) :
        """change password of an user."""
        user = self.getUser(username)
        user.validatePassword()

        #input new password
        password  = getpass.getpass("input new password: ")
        password2 = getpass.getpass("confirm new password: ")
        if password != password2: raise Exception("The two passwords is different!")

        user.changePassword(password)
        self.updateCfg()
        userLogger.info('User %s changes password.' %(user.name))

    def getUser(self, username):
        """validate if username is in users, return the user object if true."""
        if username not in self.users:
            raise Exception("%s is not a ScriptManager user! " %(username))
        return self.users[username]

    def removeUser(self, username) :
        """remove an user."""
        user = self.getUser(username)
        operator = self.validatePrivilege("remove user", user)

        if user.status =="admin" : userLogger.warning(username + " is an admin!")
        userLogger.info('%s removes %s user %s.' %(operator, user.status, username))
        del self.users[username]
        del self.cfg[username]
        self.updateCfg()

    def renameUser(self, oldName, newName, notWithScript=False, notWithOldScripts=False) :
        """rename a user."""
        user = self.getUser(oldName)
        if newName in self.users: raise Exception("%s already exists in ScriptManager!" %(newName))

        operator= self.validatePrivilege("rename user", user)

        if not notWithScript or not notWithOldScripts:
            from .script import scriptmanager
            for category in scriptmanager.categories.values():
                for script in category.scripts.values():
                    if not notWithScript:
                        script.cfg["main"]["provider"] = newName
                        script.updateCfg()
                    if not notWithOldScripts:
                        for oldScript in script.oldVersions():
                            oldScript.cfg["main"]["provider"] = newName
                            oldScript.updateCfg()
        if not notWithScript:
            userLogger.info('all provider in the scripts of user %s are renamed to %s, too.' %(oldName, newName))
        if not notWithOldScripts:
            userLogger.info('all provider in the old version scripts of user %s are renamed to %s, too.' %(oldName, newName))

        self.users[newName] = self.users.pop(oldName)
        self.cfg[newName] = self.cfg.pop(oldName)
        self.users[newName].rename(newName)
        self.updateCfg()
        userLogger.info('%s rename user %s to %s.' %(operator.name, oldName, newName))

    def validatePrivilege(self, privilege, obj=None, satisfyAll=False, errExit=True) :
        """validate an user' privilege. 
           privilege can be a list or a tuple or a string.
           obj is a user object.
           if privilege is a list or tuple, and satisfyAll =True,
           the user should have all privileges in list/tuple,
           otherwise user has only one privilege in list/tuple is ok.
        """
        if sys.version > '3':
            username = input('input your username: ')
        else:
            username = raw_input('input your username: ')
        if isinstance(username, str) and not username:
            raise Exception("User's name should not be blank!")
        user = self.getUser(username)
        user.validatePassword()
        return user.validatePrivilege(privilege, obj, satisfyAll, errExit)

    def updateCfg(self) :
        """Update users config."""
        writeJson(self.cfg, self.cfgPath)


users= Users()
